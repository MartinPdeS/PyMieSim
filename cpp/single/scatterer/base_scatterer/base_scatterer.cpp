#include "base_scatterer.h"
#include <algorithm>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <single/scatterer/coreshell/coreshell.h>
#include <single/scatterer/sphere/sphere.h>
#include <stdexcept>
#include <utils/gauss_legendre.h>

namespace {
using Direction = std::array<double, 3>;

template <typename Scalar> Scalar dot(const Direction &direction, const std::array<Scalar, 3> &field) {
    return direction[0] * field[0] + direction[1] * field[1] + direction[2] * field[2];
}

struct MieAmplitudeTerm {
    complex128 electric;
    complex128 magnetic;
    double order;
    double recurrence_ratio;
};

Direction cross(const Direction &left, const Direction &right) {
    return {left[1] * right[2] - left[2] * right[1], left[2] * right[0] - left[0] * right[2], left[0] * right[1] - left[1] * right[0]};
}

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

bool BaseScatterer::is_displaced() const {
    return position != std::array<double, 3>{};
}

size_t BaseScatterer::get_wiscombe_criterion(const double size_parameter) const {
    return static_cast<size_t>(2 + size_parameter + 4 * std::cbrt(size_parameter)) + 16;
}

std::vector<double> BaseScatterer::get_prefactor() const {
    std::vector<double> output;
    output.reserve(max_order);

    for (size_t m = 0; m < max_order; ++m) {
        const double n = static_cast<double>(m + 1);
        output.push_back((2.0 * n + 1.0) / (n * (n + 1.0)));
    }

    return output;
}

std::pair<std::vector<complex128>, std::vector<complex128>> BaseScatterer::compute_illuminated_s1s2(const std::vector<double> &phi, const BaseSource *illumination) const {
    if (!dynamic_cast<const Sphere *>(this)) {
        if (dynamic_cast<const Gaussian *>(illumination))
            throw std::invalid_argument("Gaussian requires a homogeneous Sphere or a CoreShell.");

        return compute_s1s2(phi);
    }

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

std::pair<std::vector<complex128>, std::vector<complex128>> BaseScatterer::compute_displaced_farfields(const std::vector<double> &phi, const std::vector<double> &theta, double radius, const std::shared_ptr<Gaussian> &beam) const {
    if (!dynamic_cast<const Sphere *>(this) && !dynamic_cast<const CoreShell *>(this))
        throw std::invalid_argument("Displaced Gaussian illumination requires a Sphere or CoreShell.");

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

std::tuple<std::vector<complex128>, std::vector<complex128>, FullSteradian> BaseScatterer::get_structured_farfields(const size_t &sampling, const double &radius, const std::shared_ptr<BaseSource> &source) const {

    FullSteradian mesh(sampling);
    if (const std::shared_ptr<Gaussian> beam = std::dynamic_pointer_cast<Gaussian>(source); beam && is_displaced()) {
        auto [phi_field, theta_field] = compute_displaced_farfields(mesh.spherical_mesh.phi, mesh.spherical_mesh.theta, radius, beam);
        return {std::move(phi_field), std::move(theta_field), std::move(mesh)};
    }

    std::vector<complex128> phi_field, theta_field;
    phi_field.reserve(mesh.total_size);
    theta_field.reserve(mesh.total_size);

    std::pair<std::vector<complex128>, std::vector<complex128>> s1s2 = this->compute_illuminated_s1s2(mesh.spherical.phi, source.get());

    complex128 propagator = this->get_propagator(radius, source);

    complex128 E0x = source->polarization.jones_vector[0];
    complex128 E0y = source->polarization.jones_vector[1];

    const std::vector<complex128> &S1 = s1s2.first;
    const std::vector<complex128> &S2 = s1s2.second;

    // The elevation component is parallel to the scattering plane, and the azimuth component is perpendicular.
    for (unsigned int p = 0; p < sampling; p++)
        for (unsigned int t = 0; t < sampling; t++) {
            complex128 phi_point_field = propagator * S2[p] * (E0x * cos(mesh.spherical.theta[t]) + E0y * sin(mesh.spherical.theta[t]));
            complex128 theta_point_field = propagator * S1[p] * (E0x * sin(mesh.spherical.theta[t]) - E0y * cos(mesh.spherical.theta[t]));

            phi_field.push_back(phi_point_field);
            theta_field.push_back(theta_point_field);
        }

    return std::make_tuple(phi_field, theta_field, mesh);
}

std::pair<std::vector<complex128>, std::vector<complex128>> BaseScatterer::get_unstructured_farfields(const std::vector<double> &phi, const std::vector<double> &theta, const double radius, const std::shared_ptr<BaseSource> &source) const {
    if (phi.size() != theta.size())
        throw std::invalid_argument("phi and theta must have the same number of observation angles.");
    if (const std::shared_ptr<Gaussian> beam = std::dynamic_pointer_cast<Gaussian>(source); beam && is_displaced())
        return compute_displaced_farfields(phi, theta, radius, beam);

    auto [S1, S2] = this->compute_illuminated_s1s2(phi, source.get());

    std::vector<complex128> phi_field, theta_field;

    size_t full_size = theta.size();

    phi_field.reserve(full_size);
    theta_field.reserve(full_size);

    complex128 propagator = this->get_propagator(radius, source);

    complex128 E0x = source->polarization.jones_vector[0];
    complex128 E0y = source->polarization.jones_vector[1];

    // Use the same elevation and azimuth basis as the structured fields.
    for (unsigned int idx = 0; idx < full_size; idx++) {
        complex128 phi_field_point = propagator * S2[idx] * (E0x * cos(theta[idx]) + E0y * sin(theta[idx]));
        complex128 theta_field_point = propagator * S1[idx] * (E0x * sin(theta[idx]) - E0y * cos(theta[idx]));

        phi_field.push_back(phi_field_point);
        theta_field.push_back(theta_field_point);
    }

    return std::make_pair(phi_field, theta_field);
}

std::pair<std::vector<complex128>, std::vector<complex128>> BaseScatterer::get_unstructured_farfields(const FibonacciMesh &fibonacci_mesh, const double radius, const std::shared_ptr<BaseSource> &source) const {
    return this->get_unstructured_farfields(fibonacci_mesh.spherical.phi, fibonacci_mesh.spherical.theta, radius, source);
}

std::vector<complex128> BaseScatterer::compute_dn(size_t nmx, complex128 z) const { // Page 127 of BH
    std::vector<complex128> Dn(nmx, 0.0);

    for (size_t n = nmx - 1; n > 1; --n)
        Dn[n - 1] = static_cast<double>(n) / z - (1.0 / (Dn[n] + static_cast<double>(n) / z));

    return Dn;
}

double BaseScatterer::get_spherical_asymmetry_factor() const {
    double moment = 0.0;

    for (size_t index = 0; index + 1 < max_order; ++index) {
        const double order = static_cast<double>(index + 1);
        moment += order * (order + 2.0) / (order + 1.0) * std::real(an[index] * std::conj(an[index + 1]) + bn[index] * std::conj(bn[index + 1]));
    }

    // The electric-magnetic contribution also exists for the highest retained order.
    for (size_t index = 0; index < max_order; ++index) {
        const double order = static_cast<double>(index + 1);
        moment += (2.0 * order + 1.0) / (order * (order + 1.0)) * std::real(an[index] * std::conj(bn[index]));
    }

    return 4.0 * moment / (get_Qsca() * size_parameter_squared);
}

double BaseScatterer::get_g_with_farfields(std::shared_ptr<BaseSource> source, size_t sampling) const {
    if (const Gaussian *beam = dynamic_cast<const Gaussian *>(source.get()); beam && is_displaced()) {
        // The outgoing translation phase cancels in intensity. An expansion through
        // order N has intensity harmonics through 2N, so this grid integrates both moments.
        const auto [cosines, weights] = legendre(max_order + 1);
        const size_t azimuth_count = 2 * max_order + 1;
        std::vector<double> elevations, azimuths;
        if (cosines.size() > elevations.max_size() / azimuth_count)
            throw std::invalid_argument("Gaussian angular integration requires too many observation directions.");
        const size_t direction_count = cosines.size() * azimuth_count;
        elevations.reserve(direction_count);
        azimuths.reserve(direction_count);
        for (double cosine : cosines) {
            const double elevation = std::asin(cosine);
            for (size_t azimuth = 0; azimuth < azimuth_count; ++azimuth) {
                elevations.push_back(elevation);
                azimuths.push_back(2 * Constants::PI * static_cast<double>(azimuth) / azimuth_count);
            }
        }
        const std::vector<double> intensity = get_unstructured_spf(source, elevations, azimuths, 1.0);
        double zeroth_moment = 0, first_moment = 0;
        for (size_t polar = 0; polar < cosines.size(); ++polar)
            for (size_t azimuth = 0; azimuth < azimuth_count; ++azimuth) {
                const double weighted = weights[polar] * intensity[polar * azimuth_count + azimuth];
                zeroth_moment += weighted;
                first_moment += cosines[polar] * weighted;
            }
        return first_moment / zeroth_moment;
    }

    auto [intensity, mesh] = this->get_structured_spf(source, sampling);
    return mesh.get_cos_integral(intensity) / mesh.get_integral(intensity);
}

complex128 BaseScatterer::get_coefficient(const std::string &type, const size_t order) {
    if (order > max_order)
        throw std::invalid_argument("Coefficient number is higher than computed max value: " + std::to_string(max_order));

    if (type == "a")
        return this->an.at(order);
    else if (type == "b")
        return this->bn.at(order);
    else if (type == "c")
        return this->cn.at(order);
    else if (type == "d")
        return this->dn.at(order);

    throw std::invalid_argument("Invalid type provided.");

    return 0.;
}

complex128 BaseScatterer::get_propagator(const double &radius, std::shared_ptr<BaseSource> source) const {
    const double medium_index = this->medium->get_refractive_index(source->wavelength);
    const double medium_wavenumber = source->wavenumber_vacuum * medium_index;
    const complex128 phase_argument(0.0, medium_wavenumber * radius);

    // Use the same outgoing-wave convention as the first-kind Hankel functions in the near field.
    return source->amplitude_in_medium(medium_index) * std::exp(phase_argument) / phase_argument;
}

void BaseScatterer::get_pi_tau(double mu, size_t max_order, complex128 *pin, complex128 *taun) const {
    pin[0] = 1.;
    pin[1] = 3. * mu;

    taun[0] = mu;
    taun[1] = 3.0 * cos(2. * acos(mu));

    for (size_t order = 2; order < max_order; order++) {
        pin[order] = ((2. * (double)order + 1.) * mu * pin[order - 1] - ((double)order + 1.) * pin[order - 2]) / (double)order;

        taun[order] = ((double)order + 1.) * mu * pin[order] - ((double)order + 2.) * pin[order - 1];
    }
}

std::pair<std::vector<complex128>, std::vector<complex128>> BaseScatterer::get_pi_tau(const double &mu, const size_t &max_order) const {
    std::vector<complex128> pin, taun;
    pin.reserve(max_order);
    taun.reserve(max_order);

    pin.push_back(1.);
    pin.push_back(3. * mu);

    taun.push_back(mu);
    taun.push_back(3.0 * cos(2. * acos(mu)));

    for (size_t order = 2; order < max_order; order++) {
        pin.push_back(((2. * (double)order + 1.) * mu * pin[order - 1] - ((double)order + 1.) * pin[order - 2]) / (double)order);

        taun.push_back(((double)order + 1.) * mu * pin[order] - ((double)order + 2.) * pin[order - 1]);
    }

    return std::make_pair(pin, taun);
}

std::pair<std::vector<double>, FullSteradian> BaseScatterer::get_structured_spf(std::shared_ptr<BaseSource> source, const size_t sampling, const double radius) const {
    auto [phi_field, theta_field, full_mesh] = this->get_structured_farfields(sampling, radius, source);

    std::vector<double> spf;
    spf.reserve(phi_field.size());

    for (size_t iter = 0; iter < phi_field.size(); iter++) {
        double value = pow(abs(phi_field[iter]), 2) + pow(abs(theta_field[iter]), 2);
        spf.push_back(value);
    }

    return std::make_pair(std::move(spf), std::move(full_mesh));
}

std::vector<double> BaseScatterer::get_unstructured_spf(std::shared_ptr<BaseSource> source, const std::vector<double> &phi, const std::vector<double> &theta, const double radius) const {
    auto [phi_field, theta_field] = this->get_unstructured_farfields(phi, theta, radius, source);

    std::vector<double> spf;
    spf.reserve(phi_field.size());

    for (size_t iter = 0; iter < phi_field.size(); iter++) {
        double value = pow(abs(phi_field[iter]), 2) + pow(abs(theta_field[iter]), 2);
        spf.push_back(value);
    }

    return spf;
}

std::tuple<std::vector<complex128>, std::vector<complex128>, std::vector<complex128>, std::vector<complex128>, std::vector<double>, std::vector<double>, std::vector<double>>
BaseScatterer::get_structured_total_nearfields(const std::vector<double> &x_range, const std::vector<double> &y_range, const std::vector<double> &z_range, const std::string &field_type, std::shared_ptr<BaseSource> source) {
    const int number_of_x_points = static_cast<int>(x_range.size());
    const int number_of_y_points = static_cast<int>(y_range.size());
    const int number_of_z_points = static_cast<int>(z_range.size());

    if (number_of_x_points == 0 || number_of_y_points == 0 || number_of_z_points == 0)
        throw std::runtime_error("x_range, y_range, and z_range must all be non empty.");

    if (static_cast<size_t>(number_of_x_points) > std::numeric_limits<size_t>::max() / static_cast<size_t>(number_of_y_points))
        throw std::runtime_error("Structured grid size overflow while computing number_of_x_points * number_of_y_points.");

    const size_t number_of_xy_points = number_of_x_points * number_of_y_points;

    if (number_of_xy_points > std::numeric_limits<size_t>::max() / number_of_z_points)
        throw std::runtime_error("Structured grid size overflow while computing total number of grid points.");

    const size_t total_number_of_points = number_of_xy_points * number_of_z_points;

    std::vector<double> x_coords(total_number_of_points);
    std::vector<double> y_coords(total_number_of_points);
    std::vector<double> z_coords(total_number_of_points);

#pragma omp parallel for collapse(3)
    for (int x_index = 0; x_index < number_of_x_points; ++x_index) {
        for (int y_index = 0; y_index < number_of_y_points; ++y_index) {
            for (int z_index = 0; z_index < number_of_z_points; ++z_index) {
                const size_t linear_index = x_index * (number_of_y_points * number_of_z_points) + y_index * number_of_z_points + z_index;

                x_coords[linear_index] = x_range[x_index];
                y_coords[linear_index] = y_range[y_index];
                z_coords[linear_index] = z_range[z_index];
            }
        }
    }

    std::vector<complex128> field_values = this->get_total_nearfields(x_coords, y_coords, z_coords, field_type, source);

    std::vector<complex128> field_x_components = this->get_total_nearfields(x_coords, y_coords, z_coords, "Ex", source);

    std::vector<complex128> field_y_components = this->get_total_nearfields(x_coords, y_coords, z_coords, "Ey", source);

    std::vector<complex128> field_z_components = this->get_total_nearfields(x_coords, y_coords, z_coords, "Ez", source);

    return std::make_tuple(std::move(field_values), std::move(field_x_components), std::move(field_y_components), std::move(field_z_components), std::move(x_coords), std::move(y_coords), std::move(z_coords));
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> BaseScatterer::get_unstructured_stokes(const std::vector<double> &phi, const std::vector<double> &theta, const double distance, std::shared_ptr<BaseSource> source) const {
    auto [E_phi, E_theta] = this->get_unstructured_farfields(phi, theta, distance, source);

    std::vector<double> I(E_phi.size());
    std::vector<double> Q(E_phi.size());
    std::vector<double> U(E_phi.size());
    std::vector<double> V(E_phi.size());

    double I_max = 0.0;

    for (size_t i = 0; i < E_phi.size(); ++i) {
        const double intensity = std::norm(E_phi[i]) + std::norm(E_theta[i]);
        I[i] = intensity;
        I_max = std::max(I_max, intensity);

        Q[i] = (std::norm(E_phi[i]) - std::norm(E_theta[i])) / intensity;
        U[i] = (2.0 * std::real(E_phi[i] * std::conj(E_theta[i]))) / intensity;
        V[i] = (-2.0 * std::imag(E_phi[i] * std::conj(E_theta[i]))) / intensity;
    }

    if (I_max > 0.0)
        for (double &v : I)
            v /= I_max;

    return std::make_tuple(std::move(I), std::move(Q), std::move(U), std::move(V));
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, FullSteradian> BaseScatterer::get_structured_stokes(const size_t sampling, const double distance, std::shared_ptr<BaseSource> source) const {
    auto [E_phi, E_theta, full_mesh] = this->get_structured_farfields(sampling, distance, source);

    size_t total_size = full_mesh.sampling * full_mesh.sampling;
    std::vector<double> I(total_size);
    std::vector<double> Q(total_size);
    std::vector<double> U(total_size);
    std::vector<double> V(total_size);

    double I_max = 0.0;

    for (size_t i = 0; i < total_size; ++i) {
        const double intensity = std::norm(E_phi[i]) + std::norm(E_theta[i]);
        I[i] = intensity;
        I_max = std::max(I_max, intensity);

        Q[i] = (std::norm(E_phi[i]) - std::norm(E_theta[i])) / intensity;
        U[i] = (2.0 * std::real(E_phi[i] * std::conj(E_theta[i]))) / intensity;
        V[i] = (-2.0 * std::imag(E_phi[i] * std::conj(E_theta[i]))) / intensity;
    }

    if (I_max > 0.0)
        for (double &v : I)
            v /= I_max;

    return std::make_tuple(std::move(I), std::move(Q), std::move(U), std::move(V), std::move(full_mesh));
}

std::vector<complex128> BaseScatterer::compute_incident_nearfields(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source) const {
    const bool magnetic = field_type == "Hx" || field_type == "Hy" || field_type == "Hz" || field_type == "|H|";
    if (!magnetic && field_type != "Ex" && field_type != "Ey" && field_type != "Ez" && field_type != "|E|")
        throw std::invalid_argument("Invalid field_type. Must be one of: Ex, Ey, Ez, |E|, Hx, Hy, Hz, |H|");

    const std::size_t number_of_points = x.size();
    if (number_of_points != y.size() || number_of_points != z.size())
        throw std::invalid_argument("x, y, z vectors must have the same length");

    std::vector<complex128> field_values(number_of_points);

    const double k0 = source->wavenumber_vacuum;
    const double medium_index = this->medium->get_refractive_index(source->wavelength);
    const double k_medium = k0 * medium_index;

    const double amplitude = source->amplitude_in_medium(medium_index);
    const complex128 incident_x = source->polarization.jones_vector[0] * amplitude;
    const complex128 incident_y = source->polarization.jones_vector[1] * amplitude;
    const double factor = magnetic ? medium_index / (Constants::MU0 * Constants::LIGHT_SPEED) : 1.0;
    const complex128 E0x = (magnetic ? -incident_y : incident_x) * factor;
    const complex128 E0y = (magnetic ? incident_x : incident_y) * factor;

    const complex128 i_unit(0.0, 1.0);

    for (std::size_t point_index = 0; point_index < number_of_points; ++point_index) {

        // const double x_position = x[point_index];
        // const double y_position = y[point_index];
        const double z_position = z[point_index];

        // Plane wave consistent with your BH expansion assumptions: propagation along +z in the medium
        const complex128 phase = std::exp(i_unit * complex128(k_medium * z_position, 0.0));

        const complex128 Ex_inc = E0x * phase;
        const complex128 Ey_inc = E0y * phase;
        const complex128 Ez_inc(0.0, 0.0);

        if (field_type == "Ex" || field_type == "Hx") {
            field_values[point_index] = Ex_inc;
        } else if (field_type == "Ey" || field_type == "Hy") {
            field_values[point_index] = Ey_inc;
        } else if (field_type == "Ez" || field_type == "Hz") {
            field_values[point_index] = Ez_inc;
        } else {
            const double mag = std::sqrt(std::norm(Ex_inc) + std::norm(Ey_inc) + std::norm(Ez_inc));
            field_values[point_index] = complex128(mag, 0.0);
        }
    }

    return field_values;
}

void BaseScatterer::append_property_format(std::string &output, const char *format, ...) {
    va_list arguments;
    va_start(arguments, format);
    va_list size_arguments;
    va_copy(size_arguments, arguments);
    const int length = std::vsnprintf(nullptr, 0, format, size_arguments);
    va_end(size_arguments);
    if (length < 0) {
        va_end(arguments);
        throw std::runtime_error("Could not format scatterer properties.");
    }
    std::vector<char> buffer(static_cast<std::size_t>(length) + 1);
    std::vsnprintf(buffer.data(), buffer.size(), format, arguments);
    va_end(arguments);
    output.append(buffer.data(), static_cast<std::size_t>(length));
}

void BaseScatterer::print_properties(int precision) const {
    const std::string table = this->properties_table(precision);
    std::fputs(table.c_str(), stdout);
    std::fflush(stdout);
}
