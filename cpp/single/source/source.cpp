#include "./source.h"
#include <algorithm>
#include <utils/gauss_legendre.h>

// ---------------------- BaseSource Implementation ---------------------------------------

BaseSource::BaseSource(
    double _wavelength,
    PolarizationState _polarization_state,
    double _amplitude
)
    : wavelength(_wavelength),
      polarization(_polarization_state),
      amplitude(_amplitude)
{
    this->update_derived_quantities();
    this->validate_polarization();
}


double BaseSource::amplitude_in_medium(double) const {
    return amplitude;
}

double BaseSource::compute_angular_frequency(double wavelength_meter) const
{
    if (wavelength_meter <= 0.0) {
        throw std::invalid_argument("wavelength must be positive.");
    }
    return 2.0 * Constants::PI * Constants::LIGHT_SPEED / wavelength_meter;
}

double BaseSource::compute_wavenumber_vacuum(double wavelength_meter) const
{
    if (wavelength_meter <= 0.0) {
        throw std::invalid_argument("wavelength must be positive.");
    }
    return 2.0 * Constants::PI / wavelength_meter;
}

void BaseSource::update_derived_quantities()
{
    this->wavenumber_vacuum = this->compute_wavenumber_vacuum(this->wavelength);
    this->angular_frequency = this->compute_angular_frequency(this->wavelength);
}

// ---------------------- Planewave Implementation ---------------------------------------

Planewave::Planewave(
    double _wavelength,
    PolarizationState polarization_state,
    double _amplitude)
    : BaseSource(_wavelength, polarization_state, _amplitude)
{
}


// ---------------------- GaussianPlaneWave Implementation ---------------------------------------

GaussianPlaneWave::GaussianPlaneWave(
    double _wavelength,
    PolarizationState polarization_state,
    double _numerical_aperture,
    double _optical_power)
    : BaseSource(_wavelength, polarization_state, 0.0),
      numerical_aperture(_numerical_aperture),
      optical_power(_optical_power)
{
    this->amplitude = this->compute_amplitude_from_power(this->wavelength, this->numerical_aperture, this->optical_power);
}


double GaussianPlaneWave::compute_amplitude_from_power(
    double wavelength_meter,
    double numerical_aperture_value,
    double optical_power_watt)
{
    if (wavelength_meter <= 0.0) {
        throw std::invalid_argument("wavelength must be positive.");
    }
    if (numerical_aperture_value <= 0.0) {
        throw std::invalid_argument("Numerical aperture must be positive.");
    }
    if (optical_power_watt <= 0.0) {
        throw std::invalid_argument("optical_power must be positive.");
    }

    this->waist = 0.61 * wavelength_meter / numerical_aperture_value;
    this->peak_intensity = 2.0 * optical_power_watt / (Constants::PI * this->waist * this->waist);
    return std::sqrt( 2.0 * this->peak_intensity / (Constants::LIGHT_SPEED * Constants::EPSILON0) );
}


double GaussianPlaneWave::amplitude_in_medium(double medium_index) const {
    // At fixed irradiance the peak field scales with the square root of host impedance.
    return amplitude / std::sqrt(medium_index);
}

Gaussian::Gaussian(double wavelength, PolarizationState polarization, double waist, double optical_power)
    : BaseSource(wavelength, polarization, 0), waist(waist), optical_power(optical_power) {
    if (!std::isfinite(wavelength) || !std::isfinite(waist) || waist <= 0 || !std::isfinite(optical_power) ||
        optical_power <= 0)
        throw std::invalid_argument("wavelength, waist and optical_power must be finite and positive.");
    auto &jones = this->polarization.jones_vector;
    const double norm = std::hypot(std::abs(jones[0]), std::abs(jones[1]));
    if (!(norm > 0) || !std::isfinite(norm))
        throw std::invalid_argument("Gaussian requires a nonzero polarization.");
    for (auto &component : jones)
        component /= norm;
    amplitude = std::sqrt(4 * optical_power / (Constants::PI * Constants::LIGHT_SPEED * Constants::EPSILON0)) / waist;
}

double Gaussian::amplitude_in_medium(double medium_index) const {
    return amplitude / std::sqrt(medium_index);
}

std::vector<double> Gaussian::beam_shape_coefficients(double medium_index, size_t max_order) const {
    std::lock_guard lock(coefficient_mutex);
    if (medium_index == cached_medium_index && cached_coefficients.size() >= max_order)
        return {cached_coefficients.begin(), cached_coefficients.begin() + max_order};

    const double kw = wavenumber_vacuum * medium_index * waist;
    const double scale = kw * kw / 2;
    if (!(scale > 0) || !std::isfinite(scale))
        throw std::invalid_argument("Gaussian waist in host wavelengths is outside the numerical range.");
    // The omitted tail is below exp(-40). Panels in polar angle resolve high multipole orders.
    const double upper = std::min(scale, 80.0);
    const double cone = 2 * std::asin(std::sqrt(upper / (2 * scale)));
    const size_t panels = 1 + static_cast<size_t>(max_order * cone / 8 + upper / 12);
    static const auto quadrature = legendre(16);
    const double half_width = cone / (2 * panels);
    std::vector<double> coefficients(max_order);
    double flux = 0;
    for (size_t panel = 0; panel < panels; ++panel) {
        for (size_t i = 0; i < quadrature.first.size(); ++i) {
            double alpha = half_width * (2 * panel + 1 + quadrature.first[i]);
            double mu = std::cos(alpha);
            double transverse_kw = kw * std::sin(alpha);
            // Gaussian per transverse wavevector area. The Jacobian to solid angle contributes mu.
            double spectrum = mu * std::exp(-transverse_kw * transverse_kw / 4);
            double weight = half_width * quadrature.second[i] * scale * std::sin(alpha);
            flux += weight * spectrum * spectrum;
            double previous = 0, current = 1;
            for (size_t index = 0; index < max_order; ++index) {
                double n = index + 1;
                double tau = n * mu * current - (n + 1) * previous;
                // Parallel transport of the Jones vector gives d^n_{1,1} = (pi_n + tau_n)/(n(n+1)).
                coefficients[index] += weight * spectrum * (current + tau) / (n * (n + 1));
                double next = ((2 * n + 1) * mu * current - (n + 1) * previous) / n;
                previous = current;
                current = next;
            }
        }
    }
    // Parseval's identity for axial power, relative to the paraxial reference amplitude.
    for (double &coefficient : coefficients)
        coefficient /= std::sqrt(2 * flux);
    cached_coefficients = coefficients;
    cached_medium_index = medium_index;
    return coefficients;
}
