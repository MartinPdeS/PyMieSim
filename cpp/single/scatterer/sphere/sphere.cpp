#include "./sphere.h"
#include <algorithm>
#include <cstdint>
#include <functional>

namespace {
using Direction = std::array<double, 3>;

template <typename Scalar> Scalar dot(const Direction &direction, const std::array<Scalar, 3> &field) {
    return direction[0] * field[0] + direction[1] * field[1] + direction[2] * field[2];
}

Direction cross(const Direction &left, const Direction &right) {
    return {left[1] * right[2] - left[2] * right[1], left[2] * right[0] - left[0] * right[2], left[0] * right[1] - left[1] * right[0]};
}

struct MieAmplitudeTerm {
    complex128 electric;
    complex128 magnetic;
    double order;
    double recurrence_ratio;
};

std::vector<MieAmplitudeTerm> mie_amplitude_terms(const std::vector<complex128> &electric, const std::vector<complex128> &magnetic, const std::vector<double> &prefactors) {
    std::vector<MieAmplitudeTerm> terms;
    terms.reserve(prefactors.size());
    for (size_t index = 0; index < prefactors.size(); ++index) {
        const double order = static_cast<double>(index + 1);
        terms.push_back({prefactors[index] * electric[index], prefactors[index] * magnetic[index], order, (order + 1) / order});
    }
    return terms;
}

std::pair<complex128, complex128> mie_amplitudes(double mu, const std::vector<MieAmplitudeTerm> &terms) {
    complex128 perpendicular{}, parallel{};
    double previous = 0, current = 1;
    for (const auto &[electric, magnetic, order, recurrence_ratio] : terms) {
        const double projected = mu * current;
        const double tau = order * projected - (order + 1) * previous;
        perpendicular += electric * current + magnetic * tau;
        parallel += electric * tau + magnetic * current;
        const double next = projected + recurrence_ratio * (projected - previous);
        previous = current;
        current = next;
    }
    return {perpendicular, parallel};
}
} // namespace

// ---------------------- Methods ---------------------------------------
void Sphere::init(const std::shared_ptr<BaseSource> &source, size_t _max_order) {
    if (is_displaced() && !dynamic_cast<const Gaussian *>(source.get()))
        throw std::invalid_argument("Nonzero Sphere.position requires Gaussian illumination.");

    this->material->initialize(source->wavelength);
    this->medium->initialize(source->wavelength);

    this->compute_cross_section();
    this->compute_size_parameter(source);
    this->max_order = (_max_order == 0) ? this->get_wiscombe_criterion(this->size_parameter) : _max_order;
    this->compute_an_bn(this->max_order);
}

void Sphere::compute_size_parameter(const std::shared_ptr<BaseSource> &source) {
    this->size_parameter = source->wavenumber_vacuum * this->diameter / 2 * this->medium->get_refractive_index();
    this->size_parameter_squared = pow(this->size_parameter, 2);
}

void Sphere::compute_cross_section() {
    this->cross_section = Constants::PI * std::pow(this->diameter / 2.0, 2);
}

void Sphere::compute_an_bn(size_t _max_order) {
    _max_order = (_max_order == 0 ? this->max_order : _max_order);

    an.resize(_max_order);
    bn.resize(_max_order);

    complex128 psi_n, chi_n, psi_1, chi_1, xi_n, xi_nm1, m = this->material->get_refractive_index() / this->medium->get_refractive_index(), mx = m * size_parameter, derivative_a, derivative_b;

    size_t nmx = std::max(_max_order, (size_t)std::abs(mx)) + 16;

    std::vector<complex128> Dn = this->compute_dn(nmx, mx);

    psi_1 = sin(size_parameter);
    chi_1 = cos(size_parameter);

    for (size_t order = 0; order < _max_order; ++order) {
        // Calculate psi and chi (Riccati-Bessel functions)
        double nu = order + 1;

        psi_n = +size_parameter * Spherical_::jn(nu, size_parameter);
        chi_n = -size_parameter * Spherical_::yn(nu, size_parameter);

        // Complex Riccati-Bessel functions
        xi_n = psi_n - 1.0 * complex128(0, 1) * chi_n;
        xi_nm1 = psi_1 - 1.0 * complex128(0, 1) * chi_1;

        // Derivative of the Riccati-Bessel functions
        derivative_a = Dn[order + 1] / m + nu / size_parameter;
        derivative_b = Dn[order + 1] * m + nu / size_parameter;

        // Computation of the electric and magnetic multipole coefficients
        an[order] = (derivative_a * psi_n - psi_1) / (derivative_a * xi_n - xi_nm1);
        bn[order] = (derivative_b * psi_n - psi_1) / (derivative_b * xi_n - xi_nm1);

        psi_1 = psi_n;
        chi_1 = chi_n;
    }
}

void Sphere::compute_cn_dn(size_t _max_order) {
    _max_order = (_max_order == 0 ? this->max_order : _max_order);

    cn.resize(_max_order);
    dn.resize(_max_order);

    complex128 x = size_parameter, m = this->material->get_refractive_index() / this->medium->get_refractive_index(), z = m * x;

    size_t nmx = std::max(_max_order, (size_t)std::abs(z)) + 16;

    std::vector<complex128> Cnx = std::vector<complex128>(nmx), Cnn, jnx, jnmx, yx, hx, b1x, y1x, hn1x, ax, ahx, numerator, c_denominator, d_denominator;

    b1x.push_back(+sin(x) / x);
    y1x.push_back(-cos(x) / x);

    for (size_t index = nmx; index > 1; index--)
        Cnx[index - 2] = static_cast<double>(index) - z * z / (Cnx[index - 1] + static_cast<double>(index));

    for (size_t order = 0; order < _max_order; order++) {
        Cnn.push_back(Cnx[order]);

        // jnx.push_back(compute_jn(order + 1, x));
        // jnmx.push_back(1.0 / (compute_jn(order + 1, z)));
        // yx.push_back(compute_yn(order + 1, x));
        // hx.push_back(jnx[order] + complex128(0, 1) * yx[order]);

        jnx.push_back(Spherical_::jn(order + 1, x));
        jnmx.push_back(1.0 / (Spherical_::jn(order + 1, z)));
        yx.push_back(Spherical_::yn(order + 1, x));
        hx.push_back(jnx[order] + complex128(0, 1) * yx[order]);

        b1x.push_back(jnx[order]);
        y1x.push_back(yx[order]);
        hn1x.push_back(b1x[order] + complex128(0, 1) * y1x[order]);

        ax.push_back(x * b1x[order] - (complex128)(order + 1.0) * jnx[order]);
        ahx.push_back(x * hn1x[order] - (complex128)(order + 1.0) * hx[order]);

        numerator.push_back(jnx[order] * ahx[order] - hx[order] * ax[order]);
        c_denominator.push_back(ahx[order] - hx[order] * Cnn[order]);
        d_denominator.push_back(m * m * ahx[order] - hx[order] * Cnn[order]);
        cn[order] = jnmx[order] * numerator[order] / c_denominator[order];
        dn[order] = jnmx[order] * m * numerator[order] / d_denominator[order];
    }
}

double Sphere::get_Qsca() const {
    double value = 0;

    for (size_t it = 0; it < max_order; ++it) {
        double n = (double)it + 1;
        value += (2. * n + 1.) * (pow(std::abs(this->an[it]), 2) + pow(std::abs(this->bn[it]), 2));
    }
    return value * 2. / size_parameter_squared;
}

double Sphere::get_Qext() const {
    double value = 0;
    for (size_t it = 0; it < max_order; ++it) {
        double n = (double)it + 1;
        value += (2. * n + 1.) * std::real(this->an[it] + this->bn[it]);
    }
    return value * 2. / size_parameter_squared;
}

double Sphere::get_Qback() const {
    complex128 value = 0;

    for (size_t it = 0; it < max_order; ++it) {
        double n = (double)it + 1;

        value += (2. * n + 1) * pow(-1., n) * (this->an[it] - this->bn[it]);
    }

    value = pow(std::abs(value), 2.) / size_parameter_squared;
    return std::abs(value);
}

double Sphere::get_Qforward() const {
    complex128 value = 0;

    for (size_t it = 0; it < max_order; ++it) {
        double n = (double)it + 1;

        value += (2. * n + 1) * (this->an[it] + this->bn[it]);
    }

    value = pow(std::abs(value), 2.) / size_parameter_squared;
    return std::abs(value);
}

double Sphere::get_g() const {
    return this->get_spherical_asymmetry_factor();
}

std::pair<std::vector<complex128>, std::vector<complex128>> Sphere::compute_s1s2(const std::vector<double> &phi) const {
    return compute_illuminated_s1s2(phi, nullptr);
}

std::pair<std::vector<complex128>, std::vector<complex128>> Sphere::compute_illuminated_s1s2(const std::vector<double> &phi, const BaseSource *illumination) const {
    std::vector<complex128> S1, S2;

    S1.reserve(phi.size());
    S2.reserve(phi.size());

    std::vector<double> prefactors = get_prefactor();

    if (const Gaussian *beam = dynamic_cast<const Gaussian *>(illumination)) {
        std::vector<double> coefficients = beam->beam_shape_coefficients(medium->get_refractive_index(), max_order);
        for (size_t order = 0; order < max_order; ++order)
            prefactors[order] *= coefficients[order];
    }
    const std::vector<MieAmplitudeTerm> terms = mie_amplitude_terms(an, bn, prefactors);
    for (double elevation : phi) {
        const auto [perpendicular, parallel] = mie_amplitudes(std::sin(elevation), terms);
        S1.push_back(perpendicular);
        S2.push_back(parallel);
    }

    return std::make_pair(std::move(S1), std::move(S2));
}

std::pair<std::vector<complex128>, std::vector<complex128>> Sphere::compute_displaced_farfields(const std::vector<double> &phi, const std::vector<double> &theta, double radius, const std::shared_ptr<Gaussian> &beam) const {
    if (phi.empty())
        return {};

    const double medium_index = medium->get_refractive_index(beam->wavelength);
    const double wavenumber = medium_index * beam->wavenumber_vacuum;
    const auto [x, y, z] = position;
    const Direction phase_displacement{wavenumber * x, wavenumber * y, wavenumber * z};
    if (!std::isfinite(std::hypot(phase_displacement[0], phase_displacement[1], phase_displacement[2])))
        throw std::invalid_argument("Gaussian displacement phase is outside the numerical range.");

    const std::vector<Gaussian::IncidentSample> samples = beam->displaced_angular_spectrum(medium_index, max_order, position);
    const std::vector<MieAmplitudeTerm> terms = mie_amplitude_terms(an, bn, get_prefactor());
    const complex128 propagator = get_propagator(radius, beam);
    std::vector<complex128> elevation_field(phi.size()), azimuth_field(phi.size());

#pragma omp parallel for if (phi.size() >= 32)
    for (std::int64_t index = 0; index < static_cast<std::int64_t>(phi.size()); ++index) {
        const double sin_phi = std::sin(phi[index]), cos_phi = std::cos(phi[index]);
        const double sin_theta = std::sin(theta[index]), cos_theta = std::cos(theta[index]);
        const Direction outgoing{cos_phi * cos_theta, cos_phi * sin_theta, sin_phi};
        const Direction elevation_basis{sin_phi * cos_theta, sin_phi * sin_theta, -cos_phi};
        const Direction azimuth_basis{sin_theta, -cos_theta, 0};
        complex128 elevation{}, azimuth{};
        for (const auto &[incoming, weighted_field] : samples) {
            Direction normal = cross(incoming, outgoing);
            const double length = std::sqrt(dot(normal, normal));
            if (length > 0) {
                for (double &component : normal)
                    component /= length;
            } else {
                // Collinear rays have no preferred scattering plane.
                normal = azimuth_basis;
            }
            const Direction outgoing_parallel = cross(normal, outgoing);
            const auto [s1, s2] = mie_amplitudes(std::clamp(dot(incoming, outgoing), -1.0, 1.0), terms);
            const complex128 perpendicular = s1 * dot(normal, weighted_field);
            const complex128 parallel = s2 * dot(cross(normal, incoming), weighted_field);
            elevation += perpendicular * dot(elevation_basis, normal) + parallel * dot(elevation_basis, outgoing_parallel);
            azimuth += perpendicular * dot(azimuth_basis, normal) + parallel * dot(azimuth_basis, outgoing_parallel);
        }
        // Refer the outgoing wave to the waist, which remains fixed as the sphere moves.
        const complex128 translated = propagator * std::exp(complex128(0, -dot(outgoing, phase_displacement)));
        elevation_field[index] = translated * elevation;
        azimuth_field[index] = translated * azimuth;
    }
    return {std::move(elevation_field), std::move(azimuth_field)};
}

std::vector<complex128> Sphere::get_total_nearfields(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source) {
    this->compute_cn_dn(this->max_order);

    if (field_type != "Ex" && field_type != "Ey" && field_type != "Ez" && field_type != "|E|")
        throw std::invalid_argument("Invalid field_type. Must be one of: Ex, Ey, Ez, |E|");

    const std::size_t number_of_points = x.size();
    if (number_of_points != y.size() || number_of_points != z.size())
        throw std::invalid_argument("x, y, z vectors must have the same length");

    std::vector<complex128> field_values(number_of_points);

    const double radius_particle = 0.5 * this->diameter;

    const complex128 particle_refractive_index = this->material->get_refractive_index();

    const double k0 = source->wavenumber_vacuum;
    const double medium_index = this->medium->get_refractive_index();
    const double k_medium = k0 * medium_index;

    const complex128 k_particle = complex128(k0, 0.0) * particle_refractive_index;

    const complex128 i_unit(0.0, 1.0);

    const double amplitude = source->amplitude_in_medium(medium_index);
    const complex128 E0x = source->polarization.jones_vector[0] * amplitude;
    const complex128 E0y = source->polarization.jones_vector[1] * amplitude;

    auto clamp_m1_p1_local = [](double value) -> double {
        if (value < -1.0)
            return -1.0;
        if (value > 1.0)
            return 1.0;
        return value;
    };

    auto i_to_n = [&](std::size_t n) -> complex128 {
        switch (n & 3u) {
        case 0u:
            return complex128(1.0, 0.0);
        case 1u:
            return complex128(0.0, 1.0);
        case 2u:
            return complex128(-1.0, 0.0);
        default:
            return complex128(0.0, -1.0);
        }
    };

    auto compute_zn_and_dpsi_over_kr = [&](std::size_t n, const complex128 &kr, bool use_hankel) -> std::tuple<complex128, complex128, complex128> {
        // z_n(kr) where z is j or h1
        // dpsi = d/d(kr)[ kr z_n(kr) ] = kr z_{n-1}(kr) - n z_n(kr)
        // return ( z_n(kr), z_n(kr)/(kr), dpsi/(kr) )

        const double nd = static_cast<double>(n);
        const double nm1d = static_cast<double>(n - 1);

        complex128 zn;
        complex128 znm1;

        if (!use_hankel) {
            zn = Spherical_::jn(nd, kr);
            znm1 = (n == 1) ? Spherical_::jn(0.0, kr) : Spherical_::jn(nm1d, kr);
        } else {
            zn = Spherical_::H1n(nd, kr);
            znm1 = (n == 1) ? Spherical_::H1n(0.0, kr) : Spherical_::H1n(nm1d, kr);
        }

        const complex128 z_over_kr = zn / kr;
        const complex128 dpsi_over_kr = znm1 - nd * z_over_kr;

        return {zn, z_over_kr, dpsi_over_kr};
    };

    for (std::size_t point_index = 0; point_index < number_of_points; ++point_index) {

        const double x_position = x[point_index];
        const double y_position = y[point_index];
        const double z_position = z[point_index];

        const double r_cartesian = std::sqrt(x_position * x_position + y_position * y_position + z_position * z_position);

        const bool is_inside = r_cartesian < radius_particle;
        const complex128 kr_inside = k_particle * r_cartesian;

        if (is_inside && std::abs(kr_inside) < 1e-15) {
            // Only the regular electric dipole survives as k_particle * r tends to zero.
            const complex128 center_x = dn.front() * E0x;
            const complex128 center_y = dn.front() * E0y;
            if (field_type == "Ex")
                field_values[point_index] = center_x;
            else if (field_type == "Ey")
                field_values[point_index] = center_y;
            else if (field_type == "|E|")
                field_values[point_index] = std::hypot(std::abs(center_x), std::abs(center_y));
            continue;
        }

        const double mu_raw = z_position / r_cartesian;
        const double mu = clamp_m1_p1_local(mu_raw);
        const double theta = std::acos(mu);
        const double phi = std::atan2(y_position, x_position);

        const double sin_theta = std::sin(theta);
        const double cos_theta = std::cos(theta);
        const double sin_phi = std::sin(phi);
        const double cos_phi = std::cos(phi);

        const complex128 kr_outside = complex128(k_medium * r_cartesian, 0.0);

        const complex128 kr_used_for_regular = is_inside ? kr_inside : kr_outside;
        const complex128 kr_used_for_hankel = kr_outside;

        auto [pi_vector, tau_vector] = this->get_pi_tau(mu, this->max_order);

        complex128 Er_x(0.0, 0.0), Etheta_x(0.0, 0.0), Ephi_x(0.0, 0.0);
        complex128 Er_y(0.0, 0.0), Etheta_y(0.0, 0.0), Ephi_y(0.0, 0.0);

        for (std::size_t n = 1; n <= this->max_order; ++n) {

            const double nd = static_cast<double>(n);

            const complex128 En = i_to_n(n) * (2.0 * nd + 1.0) / (nd * (nd + 1.0));

            const complex128 pi_n = pi_vector[n - 1];
            const complex128 tau_n = tau_vector[n - 1];

            const complex128 Pn1 = pi_n * complex128(sin_theta, 0.0);

            const complex128 a_n = this->an[n - 1];
            const complex128 b_n = this->bn[n - 1];
            const complex128 c_n = this->cn[n - 1];
            const complex128 d_n = this->dn[n - 1];

            const complex128 nn1 = complex128(nd * (nd + 1.0), 0.0);

            const bool use_hankel_for_incident = false;
            const bool use_hankel_for_scattered = true;

            auto [zn_regular, z_regular_over_kr, dpsi_regular_over_kr] = compute_zn_and_dpsi_over_kr(n, kr_used_for_regular, use_hankel_for_incident);

            complex128 zn_hankel(0.0, 0.0), z_hankel_over_kr(0.0, 0.0), dpsi_hankel_over_kr(0.0, 0.0);

            if (!is_inside)
                std::tie(zn_hankel, z_hankel_over_kr, dpsi_hankel_over_kr) = compute_zn_and_dpsi_over_kr(n, kr_used_for_hankel, use_hankel_for_scattered);

            // Regular (incident outside, internal inside)
            const complex128 Mo_r_j(0.0, 0.0);
            const complex128 Mo_t_j = complex128(cos_phi, 0.0) * pi_n * zn_regular;
            const complex128 Mo_p_j = complex128(-sin_phi, 0.0) * tau_n * zn_regular;

            const complex128 Me_r_j(0.0, 0.0);
            const complex128 Me_t_j = complex128(sin_phi, 0.0) * pi_n * zn_regular;
            const complex128 Me_p_j = complex128(cos_phi, 0.0) * tau_n * zn_regular;

            const complex128 Ne_r_j = complex128(cos_phi, 0.0) * nn1 * Pn1 * z_regular_over_kr;
            const complex128 Ne_t_j = complex128(cos_phi, 0.0) * tau_n * dpsi_regular_over_kr;
            const complex128 Ne_p_j = complex128(-sin_phi, 0.0) * pi_n * dpsi_regular_over_kr;

            const complex128 No_r_j = complex128(sin_phi, 0.0) * nn1 * Pn1 * z_regular_over_kr;
            const complex128 No_t_j = complex128(sin_phi, 0.0) * tau_n * dpsi_regular_over_kr;
            const complex128 No_p_j = complex128(cos_phi, 0.0) * pi_n * dpsi_regular_over_kr;

            if (!is_inside) {

                // Outgoing (scattered) uses outside argument
                const complex128 Mo_r_h(0.0, 0.0);
                const complex128 Mo_t_h = complex128(cos_phi, 0.0) * pi_n * zn_hankel;
                const complex128 Mo_p_h = complex128(-sin_phi, 0.0) * tau_n * zn_hankel;

                const complex128 Me_r_h(0.0, 0.0);
                const complex128 Me_t_h = complex128(sin_phi, 0.0) * pi_n * zn_hankel;
                const complex128 Me_p_h = complex128(cos_phi, 0.0) * tau_n * zn_hankel;

                const complex128 Ne_r_h = complex128(cos_phi, 0.0) * nn1 * Pn1 * z_hankel_over_kr;
                const complex128 Ne_t_h = complex128(cos_phi, 0.0) * tau_n * dpsi_hankel_over_kr;
                const complex128 Ne_p_h = complex128(-sin_phi, 0.0) * pi_n * dpsi_hankel_over_kr;

                const complex128 No_r_h = complex128(sin_phi, 0.0) * nn1 * Pn1 * z_hankel_over_kr;
                const complex128 No_t_h = complex128(sin_phi, 0.0) * tau_n * dpsi_hankel_over_kr;
                const complex128 No_p_h = complex128(cos_phi, 0.0) * pi_n * dpsi_hankel_over_kr;

                // Total outside = incident + scattered

                // Incident x
                Er_x += En * (Mo_r_j - i_unit * Ne_r_j);
                Etheta_x += En * (Mo_t_j - i_unit * Ne_t_j);
                Ephi_x += En * (Mo_p_j - i_unit * Ne_p_j);

                // Scattered x
                Er_x += En * (i_unit * a_n * Ne_r_h - b_n * Mo_r_h);
                Etheta_x += En * (i_unit * a_n * Ne_t_h - b_n * Mo_t_h);
                Ephi_x += En * (i_unit * a_n * Ne_p_h - b_n * Mo_p_h);

                // Incident y
                Er_y += En * (Me_r_j - i_unit * No_r_j);
                Etheta_y += En * (Me_t_j - i_unit * No_t_j);
                Ephi_y += En * (Me_p_j - i_unit * No_p_j);

                // Scattered y
                Er_y += En * (i_unit * a_n * No_r_h - b_n * Me_r_h);
                Etheta_y += En * (i_unit * a_n * No_t_h - b_n * Me_t_h);
                Ephi_y += En * (i_unit * a_n * No_p_h - b_n * Me_p_h);

            } else {

                // Total inside = internal field only
                // Internal field must be evaluated with k_particle r (handled by kr_used_for_regular)

                // Internal x
                Er_x += En * (c_n * Mo_r_j - i_unit * d_n * Ne_r_j);
                Etheta_x += En * (c_n * Mo_t_j - i_unit * d_n * Ne_t_j);
                Ephi_x += En * (c_n * Mo_p_j - i_unit * d_n * Ne_p_j);

                // Internal y
                Er_y += En * (c_n * Me_r_j - i_unit * d_n * No_r_j);
                Etheta_y += En * (c_n * Me_t_j - i_unit * d_n * No_t_j);
                Ephi_y += En * (c_n * Me_p_j - i_unit * d_n * No_p_j);
            }
        }

        const complex128 Er = E0x * Er_x + E0y * Er_y;
        const complex128 Etheta = E0x * Etheta_x + E0y * Etheta_y;
        const complex128 Ephi = E0x * Ephi_x + E0y * Ephi_y;

        const complex128 Ex = Er * (sin_theta * cos_phi) + Etheta * (cos_theta * cos_phi) + Ephi * (-sin_phi);

        const complex128 Ey = Er * (sin_theta * sin_phi) + Etheta * (cos_theta * sin_phi) + Ephi * (cos_phi);

        const complex128 Ez = Er * (cos_theta) + Etheta * (-sin_theta);

        if (field_type == "Ex") {
            field_values[point_index] = Ex;
        } else if (field_type == "Ey") {
            field_values[point_index] = Ey;
        } else if (field_type == "Ez") {
            field_values[point_index] = Ez;
        } else {
            const double mag = std::sqrt(std::norm(Ex) + std::norm(Ey) + std::norm(Ez));
            field_values[point_index] = complex128(mag, 0.0);
        }
    }

    return field_values;
}

std::vector<complex128> Sphere::get_scattered_nearfields(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source) {
    this->compute_an_bn(this->max_order); // or whatever computes an,bn

    if (field_type != "Ex" && field_type != "Ey" && field_type != "Ez" && field_type != "|E|")
        throw std::invalid_argument("Invalid field_type. Must be one of: Ex, Ey, Ez, |E|");

    const std::size_t number_of_points = x.size();
    if (number_of_points != y.size() || number_of_points != z.size())
        throw std::invalid_argument("x, y, z vectors must have the same length");

    std::vector<complex128> field_values(number_of_points);

    const double radius_particle = 0.5 * this->diameter;

    const double k0 = source->wavenumber_vacuum;
    const double medium_index = this->medium->get_refractive_index();
    const double k_medium = k0 * medium_index;

    const complex128 i_unit(0.0, 1.0);

    const double amplitude = source->amplitude_in_medium(medium_index);
    const complex128 E0x = source->polarization.jones_vector[0] * amplitude;
    const complex128 E0y = source->polarization.jones_vector[1] * amplitude;

    std::function<double(double)> clamp_m1_p1_local = [](double value) -> double {
        if (value < -1.0)
            return -1.0;
        if (value > 1.0)
            return 1.0;
        return value;
    };

    std::function<complex128(std::size_t)> i_to_n = [&](std::size_t n) -> complex128 {
        switch (n & 3u) {
        case 0u:
            return complex128(1.0, 0.0);
        case 1u:
            return complex128(0.0, 1.0);
        case 2u:
            return complex128(-1.0, 0.0);
        default:
            return complex128(0.0, -1.0);
        }
    };

    std::function<std::tuple<complex128, complex128, complex128>(std::size_t, const complex128 &)> compute_hn_and_dpsi_over_kr = [&](std::size_t n, const complex128 &kr) -> std::tuple<complex128, complex128, complex128> {
        const double nd = static_cast<double>(n);
        const double nm1d = static_cast<double>(n - 1);

        const complex128 hn = Spherical_::H1n(nd, kr);
        const complex128 hnm1 = (n == 1) ? Spherical_::H1n(0.0, kr) : Spherical_::H1n(nm1d, kr);

        const complex128 dpsi = kr * hnm1 - nd * hn;

        const complex128 h_over_kr = hn / kr;
        const complex128 dpsi_over_kr = dpsi / kr;

        return {hn, h_over_kr, dpsi_over_kr};
    };

    // If field_type == "|E|" we need all components to build magnitude
    const bool need_vector_magnitude = (field_type == "|E|");

    for (std::size_t point_index = 0; point_index < number_of_points; ++point_index) {

        const double x_position = x[point_index];
        const double y_position = y[point_index];
        const double z_position = z[point_index];

        const double r_cartesian = std::sqrt(x_position * x_position + y_position * y_position + z_position * z_position);

        if (r_cartesian < 1e-15) {
            field_values[point_index] = complex128(0.0, 0.0);
            continue;
        }

        const bool is_inside = (r_cartesian < radius_particle);
        if (is_inside) {
            field_values[point_index] = complex128(0.0, 0.0);
            continue;
        }

        const double mu_raw = z_position / r_cartesian;
        const double mu = clamp_m1_p1_local(mu_raw);

        const double theta = std::acos(mu);
        const double phi = std::atan2(y_position, x_position);

        const double sin_theta = std::sin(theta);
        const double cos_theta = std::cos(theta);
        const double sin_phi = std::sin(phi);
        const double cos_phi = std::cos(phi);

        const complex128 kr = complex128(k_medium * r_cartesian, 0.0);

        auto [pi_vector, tau_vector] = this->get_pi_tau(mu, this->max_order);

        complex128 Er_x(0.0, 0.0), Etheta_x(0.0, 0.0), Ephi_x(0.0, 0.0);
        complex128 Er_y(0.0, 0.0), Etheta_y(0.0, 0.0), Ephi_y(0.0, 0.0);

        for (std::size_t n = 1; n <= this->max_order; ++n) {

            const double nd = static_cast<double>(n);

            const complex128 En = i_to_n(n) * (2.0 * nd + 1.0) / (nd * (nd + 1.0));

            const complex128 pi_n = pi_vector[n - 1];
            const complex128 tau_n = tau_vector[n - 1];
            const complex128 Pn1 = pi_n * complex128(sin_theta, 0.0);

            const complex128 a_n = this->an[n - 1];
            const complex128 b_n = this->bn[n - 1];

            const complex128 nn1 = complex128(nd * (nd + 1.0), 0.0);

            auto [hn, h_over_kr, dpsi_over_kr] = compute_hn_and_dpsi_over_kr(n, kr);

            // Outgoing (scattered)
            const complex128 Mo_r_h(0.0, 0.0);
            const complex128 Mo_t_h = complex128(cos_phi, 0.0) * pi_n * hn;
            const complex128 Mo_p_h = complex128(-sin_phi, 0.0) * tau_n * hn;

            const complex128 Me_r_h(0.0, 0.0);
            const complex128 Me_t_h = complex128(sin_phi, 0.0) * pi_n * hn;
            const complex128 Me_p_h = complex128(cos_phi, 0.0) * tau_n * hn;

            const complex128 Ne_r_h = complex128(cos_phi, 0.0) * nn1 * Pn1 * h_over_kr;
            const complex128 Ne_t_h = complex128(cos_phi, 0.0) * tau_n * dpsi_over_kr;
            const complex128 Ne_p_h = complex128(-sin_phi, 0.0) * pi_n * dpsi_over_kr;

            const complex128 No_r_h = complex128(sin_phi, 0.0) * nn1 * Pn1 * h_over_kr;
            const complex128 No_t_h = complex128(sin_phi, 0.0) * tau_n * dpsi_over_kr;
            const complex128 No_p_h = complex128(cos_phi, 0.0) * pi_n * dpsi_over_kr;

            // Scattered x
            Er_x += En * (i_unit * a_n * Ne_r_h - b_n * Mo_r_h);
            Etheta_x += En * (i_unit * a_n * Ne_t_h - b_n * Mo_t_h);
            Ephi_x += En * (i_unit * a_n * Ne_p_h - b_n * Mo_p_h);

            // Scattered y
            Er_y += En * (i_unit * a_n * No_r_h - b_n * Me_r_h);
            Etheta_y += En * (i_unit * a_n * No_t_h - b_n * Me_t_h);
            Ephi_y += En * (i_unit * a_n * No_p_h - b_n * Me_p_h);
        }

        // Combine arbitrary incident polarization
        const complex128 Er = E0x * Er_x + E0y * Er_y;
        const complex128 Etheta = E0x * Etheta_x + E0y * Etheta_y;
        const complex128 Ephi = E0x * Ephi_x + E0y * Ephi_y;

        // Convert spherical to Cartesian
        const complex128 Ex = Er * (sin_theta * cos_phi) + Etheta * (cos_theta * cos_phi) + Ephi * (-sin_phi);

        const complex128 Ey = Er * (sin_theta * sin_phi) + Etheta * (cos_theta * sin_phi) + Ephi * (cos_phi);

        const complex128 Ez = Er * (cos_theta) + Etheta * (-sin_theta);

        if (!need_vector_magnitude) {
            if (field_type == "Ex")
                field_values[point_index] = Ex;
            else if (field_type == "Ey")
                field_values[point_index] = Ey;
            else
                field_values[point_index] = Ez;
        } else {
            const double mag = std::sqrt(std::norm(Ex) + std::norm(Ey) + std::norm(Ez));
            field_values[point_index] = complex128(mag, 0.0);
        }
    }

    return field_values;
}

std::string Sphere::properties_table(int precision) const {
    std::string output;

    const double radius_m = 0.5 * this->diameter;
    const double volume_m3 = (4.0 / 3.0) * Constants::PI * std::pow(radius_m, 3);
    const double cross_section_m2 = Constants::PI * std::pow(radius_m, 2);

    // Header
    append_property_format(output, "\n");
    append_property_format(output, "Scatterer Type: Sphere\n");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "property", precision, 0.0, "unit");
    append_property_format(output, "-----------------|--------------------|------\n");

    // Geometry
    append_property_format(output, "%-16s | %.*e | %-6s\n", "size_parameter", precision, this->size_parameter, "");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "radius", precision, radius_m, "m");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "RI real", precision, this->material->get_refractive_index().real(), "");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "RI imag", precision, this->material->get_refractive_index().imag(), "");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "medium RI", precision, this->medium->get_refractive_index(), "");

    append_property_format(output, "%-16s | %.*e | %-6s\n", "volume", precision, volume_m3, "m^3");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "cross_section", precision, cross_section_m2, "m^2");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "g", precision, this->get_g(), "");

    // Efficiencies (dimensionless)
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Qsca", precision, this->get_Qsca(), "");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Qext", precision, this->get_Qext(), "");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Qabs", precision, this->get_Qabs(), "");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Qback", precision, this->get_Qback(), "");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Qratio", precision, this->get_Qratio(), "");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Qpr", precision, this->get_Qpr(), "");

    // Cross sections (m^2)
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Csca", precision, this->get_Csca(), "m^2");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Cext", precision, this->get_Cext(), "m^2");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Cabs", precision, this->get_Cabs(), "m^2");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Cback", precision, this->get_Cback(), "m^2");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Cratio", precision, this->get_Cratio(), "m^2");
    append_property_format(output, "%-16s | %.*e | %-6s\n", "Cpr", precision, this->get_Cpr(), "m^2");

    append_property_format(output, "\n");

    return output;
}
