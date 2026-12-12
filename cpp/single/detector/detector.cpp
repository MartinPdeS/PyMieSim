#include <single/detector/coherent_mode.h>
#include <single/detector/integrating_sphere.h>
#include <single/detector/photodiode.h>

namespace {
double peak_field_to_irradiance_factor(const BaseScatterer &scatterer) {
    // Cycle-averaged Poynting flux for a peak electric-field phasor in a lossless medium.
    return 0.5 * scatterer.medium->get_refractive_index() * Constants::EPSILON0 * Constants::LIGHT_SPEED;
}

std::tuple<std::vector<complex128>, std::vector<complex128>> project_farfields(const FibonacciMesh &mesh, const std::vector<complex128> &elevation_field, const std::vector<complex128> &azimuth_field) {
    std::vector<complex128> horizontal_projection(elevation_field.size());
    std::vector<complex128> vertical_projection(elevation_field.size());

    for (size_t i = 0; i < elevation_field.size(); ++i) {
        // The mesh's parallel basis points towards increasing polar angle, opposite to elevation.
        horizontal_projection[i] = azimuth_field[i] * mesh.horizontal_perpendicular_projection[i] - elevation_field[i] * mesh.horizontal_parallel_projection[i];
        vertical_projection[i] = azimuth_field[i] * mesh.vertical_perpendicular_projection[i] - elevation_field[i] * mesh.vertical_parallel_projection[i];
    }

    return {std::move(horizontal_projection), std::move(vertical_projection)};
}
} // namespace

void BaseDetector::prepare_mesh(const std::shared_ptr<BaseScatterer> &scatterer, double wavelength) {
    if (!medium)
        throw std::invalid_argument("A detector medium is required to prepare the mesh.");
    const double scatterer_index = scatterer->medium->get_refractive_index();
    if (prepared_medium == medium && prepared_wavelength == wavelength && prepared_scatterer_index == scatterer_index) {
        // Angular weights are also exposed as a writable NumPy view.
        refresh_scalar_field();
        return;
    }
    prepared_medium.reset();
    medium->initialize(wavelength);
    initialize_mesh(scatterer);
    prepared_medium = medium;
    prepared_wavelength = wavelength;
    prepared_scatterer_index = scatterer_index;
}

std::vector<double> BaseDetector::get_poynting_field(std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source, double distance) const {
    auto [elevation_field, azimuth_field] = scatterer->get_unstructured_farfields(this->fibonacci_mesh, distance, source);
    const double irradiance_factor = peak_field_to_irradiance_factor(*scatterer);

    std::vector<double> poynting(elevation_field.size());
    for (size_t i = 0; i < elevation_field.size(); ++i)
        poynting[i] = irradiance_factor * (std::norm(elevation_field[i]) + std::norm(azimuth_field[i]));

    return poynting;
}

double BaseDetector::get_energy_flow(std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source) const {
    const double distance = 1.0;
    const std::vector<double> poynting_vector = this->get_poynting_field(scatterer, source, distance);

    const double dA = distance * distance * this->fibonacci_mesh.dOmega;

    return trapz(poynting_vector, dA);
}

template <class T> inline double BaseDetector::get_norm1_squared(const std::vector<T> &array) const {
    T sum = 0.0;

    for (T v : array)
        sum += v;

    return pow(abs(sum), 2);
}

template <class T> inline double BaseDetector::get_norm2_squared(const std::vector<T> &array) const {
    T sum = 0.0;

    for (T v : array)
        sum += pow(abs(v), 2);

    return abs(sum);
}

template <class T> inline void BaseDetector::square_array(std::vector<T> &array) {
    for (T &v : array)
        v = pow(abs(v), 2);
}

void BaseDetector::parse_mode(const std::string &mode_number) {
    if (mode_number.size() < 4)
        throw std::invalid_argument("mode string too short, need at least 4 chars");

    this->mode_id.mode_family = mode_number.substr(0, 2);
    char c0 = mode_number[2], c1 = mode_number[3];
    if (!std::isdigit(c0) || !std::isdigit(c1))
        throw std::invalid_argument("expected digits in positions 2 and 3");
    this->mode_id.number_0 = c0 - '0';
    this->mode_id.number_1 = c1 - '0';
}

void BaseDetector::apply_interface_transmission_to_fields(std::vector<complex128> &theta_field, std::vector<complex128> &phi_field) const {
    if (this->interface_t_s.size() != theta_field.size() || this->interface_t_p.size() != phi_field.size())
        throw std::runtime_error("interface transmission not initialized or size mismatch.");

    // Interface normal (detector axis)
    const double nx = 0.0;
    const double ny = 0.0;
    const double nz = 1.0;

    for (size_t i = 0; i < theta_field.size(); ++i) {

        const double kx = this->fibonacci_mesh.cartesian.x[i];
        const double ky = this->fibonacci_mesh.cartesian.y[i];
        const double kz = this->fibonacci_mesh.cartesian.z[i];

        // Guard: only forward hemisphere
        if (kz <= 0.0) {
            theta_field[i] = complex128(0.0, 0.0);
            phi_field[i] = complex128(0.0, 0.0);
            continue;
        }

        // Convert direction to spherical angles
        const double theta = std::acos(clamp_m1_p1(kz));
        const double phi = std::atan2(ky, kx);

        const double sin_theta = std::sin(theta);
        const double cos_theta = std::cos(theta);
        const double sin_phi = std::sin(phi);
        const double cos_phi = std::cos(phi);

        // Spherical basis vectors in cartesian coordinates
        // e_theta = (cosθ cosφ, cosθ sinφ, -sinθ)
        // e_phi   = (-sinφ,     cosφ,      0)
        const double e_theta_x = cos_theta * cos_phi;
        const double e_theta_y = cos_theta * sin_phi;
        const double e_theta_z = -sin_theta;

        const double e_phi_x = -sin_phi;
        const double e_phi_y = cos_phi;
        const double e_phi_z = 0.0;

        // Field in cartesian: E = Eθ eθ + Eφ eφ
        const complex128 Ex = theta_field[i] * e_theta_x + phi_field[i] * e_phi_x;
        const complex128 Ey = theta_field[i] * e_theta_y + phi_field[i] * e_phi_y;
        const complex128 Ez = theta_field[i] * e_theta_z + phi_field[i] * e_phi_z;

        // s direction: s = normalize(n x k)
        double sx = ny * kz - nz * ky; // 0*kz - 1*ky = -ky
        double sy = nz * kx - nx * kz; // 1*kx - 0*kz = kx
        double sz = nx * ky - ny * kx; // 0

        const double s_norm = std::sqrt(sx * sx + sy * sy + sz * sz);

        // If k parallel to n, polarization basis is degenerate. Choose identity.
        if (s_norm == 0.0)
            continue;

        sx /= s_norm;
        sy /= s_norm;
        sz /= s_norm;

        // p direction: p = s x k
        const double px = sy * kz - sz * ky;
        const double py = sz * kx - sx * kz;
        const double pz = sx * ky - sy * kx;

        // Decompose E into s and p
        const complex128 E_s = Ex * sx + Ey * sy + Ez * sz;
        const complex128 E_p = Ex * px + Ey * py + Ez * pz;

        // Apply Fresnel amplitude transmissions
        const double t_s = this->interface_t_s[i];
        const double t_p = this->interface_t_p[i];

        const complex128 Ex_t = E_s * (t_s * sx) + E_p * (t_p * px);
        const complex128 Ey_t = E_s * (t_s * sy) + E_p * (t_p * py);
        const complex128 Ez_t = E_s * (t_s * sz) + E_p * (t_p * pz);

        // Project back onto spherical basis
        theta_field[i] = Ex_t * e_theta_x + Ey_t * e_theta_y + Ez_t * e_theta_z;
        phi_field[i] = Ex_t * e_phi_x + Ey_t * e_phi_y + Ez_t * e_phi_z;
    }
}

// ------------------------- Photodiode -------------------------
// --------------------------------------------------------------
void Photodiode::initialize_mesh(const std::shared_ptr<BaseScatterer> scatterer) {
    prepared_medium.reset();
    // this->apply_interface_transmission_to_fields(theta_field, phi_field);

    this->snell_interface.set_media(scatterer->medium->get_refractive_index(), this->medium->get_refractive_index());

    double theta_s_max = 0.0;
    double theta_s_min = 0.0;

    this->snell_interface.compute_snell_mapped_angle_bounds(this->numerical_aperture, this->cache_numerical_aperture, theta_s_max, theta_s_min);

    this->max_angle = theta_s_max;
    this->min_angle = theta_s_min;

    this->fibonacci_mesh = FibonacciMesh(
        this->sampling, this->max_angle, this->min_angle, this->phi_offset, this->gamma_offset,
        0 // rotation
    );

    this->set_intrinsic_scalar_field(this->mode_field.get_unstructured(this->fibonacci_mesh.base_cartesian.x, this->fibonacci_mesh.base_cartesian.y));

    this->snell_interface.compute_fresnel_amplitude_transmission_on_mesh(this->fibonacci_mesh, this->interface_t_s, this->interface_t_p);
}

void Photodiode::apply_scalar_field(std::vector<complex128> &field0, std::vector<complex128> &field1) const // Theta = Para
{
    for (size_t i = 0; i < field0.size(); i++) {
        field0[i] *= this->scalar_field[i];
        field1[i] *= this->scalar_field[i];
    }
}

std::vector<complex128> Photodiode::get_structured_scalarfield(const size_t sampling) const {
    // Define the spatial extent (adjust as needed)
    const double xmin = -1.0;
    const double xmax = 1.0;
    const double ymin = -1.0;
    const double ymax = 1.0;

    std::vector<double> x_coords(sampling);
    std::vector<double> y_coords(sampling);
    const double dx = (xmax - xmin) / (sampling - 1);
    const double dy = (ymax - ymin) / (sampling - 1);

    for (size_t i = 0; i < sampling; ++i) {
        x_coords[i] = xmin + i * dx;
        y_coords[i] = ymin + i * dy;
    }

    // Generate structured meshgrid (flattened)
    std::vector<double> X_flat, Y_flat;
    X_flat.reserve(sampling * sampling);
    Y_flat.reserve(sampling * sampling);

    for (size_t j = 0; j < sampling; ++j) {
        for (size_t i = 0; i < sampling; ++i) {
            X_flat.push_back(x_coords[i]); // column (x)
            Y_flat.push_back(y_coords[j]); // row (y)
        }
    }

    // Compute unstructured field
    std::vector<complex128> output = this->mode_field.get_unstructured(X_flat, Y_flat);

    return output;
}

DetectorJones compose_optics(const OpticalPath &path, size_t index, bool sequential) {
    DetectorJones matrix{1., 0., 0., 1.};

    // Decode the fastest Cartesian axis first, multiplying on the right
    // so the first physical element acts first on the incident column.
    for (auto element = path.rbegin(); element != path.rend(); ++element) {
        const auto &[name, angles, transmission] = *element;
        const double angle = angles.at(sequential ? index : index % angles.size());

        if (!sequential)
            index /= angles.size();

        const double cosine = std::cos(angle);
        const double sine = std::sin(angle);
        const auto xx = cosine * cosine + transmission * sine * sine;
        const auto xy = (1. - transmission) * sine * cosine;
        const auto yy = sine * sine + transmission * cosine * cosine;
        const auto [a, b, c, d] = matrix;
        matrix = {a * xx + b * xy, a * xy + b * yy, c * xx + d * xy, c * xy + d * yy};
    }

    return matrix;
}

double CollectedPower::transmitted(const DetectorJones &matrix) const {
    // Trace of J C J*, where C is the aperture-integrated coherency matrix.
    const auto &[a, b, c, d] = matrix;
    const double diagonal = (std::norm(a) + std::norm(c)) * vertical + (std::norm(b) + std::norm(d)) * horizontal;
    const double interference = 2. * std::real((a * std::conj(b) + c * std::conj(d)) * correlation);
    return std::max(diagonal + interference, 0.);
}

std::tuple<std::vector<complex128>, std::vector<complex128>> Photodiode::projected_fields(std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source) {
    prepare_mesh(scatterer, source->wavelength);
    auto [elevation_field, azimuth_field] = scatterer->get_unstructured_farfields(this->fibonacci_mesh, 1.0, source);
    auto [horizontal, vertical] = project_farfields(this->fibonacci_mesh, elevation_field, azimuth_field);
    this->apply_scalar_field(horizontal, vertical);
    return {std::move(vertical), std::move(horizontal)};
}

CollectedPower Photodiode::collect_power(std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source) {
    auto [vertical, horizontal] = projected_fields(scatterer, source);
    complex128 correlation = 0.;

    for (size_t i = 0; i < vertical.size(); ++i)
        correlation += vertical[i] * std::conj(horizontal[i]);

    const double scale = peak_field_to_irradiance_factor(*scatterer) * this->fibonacci_mesh.dOmega;
    return {scale * get_norm2_squared(vertical), scale * get_norm2_squared(horizontal), scale * correlation};
}

double Photodiode::get_coupling(std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source) {
    if (optics)
        return collect_power(scatterer, source).transmitted(*optics);

    auto [vertical, horizontal] = projected_fields(scatterer, source);
    double coupling = 0.;

    if (polarization_filter.is_empty) {
        coupling = get_norm2_squared(vertical) + get_norm2_squared(horizontal);
    } else {
        // Project before squaring to retain precision near extinction.
        const auto x = std::conj(polarization_filter.jones_vector[0]);
        const auto y = std::conj(polarization_filter.jones_vector[1]);

        for (size_t i = 0; i < vertical.size(); ++i)
            coupling += std::norm(x * vertical[i] + y * horizontal[i]);
    }

    return peak_field_to_irradiance_factor(*scatterer) * coupling * this->fibonacci_mesh.dOmega;
}

// ------------------------- Coherent Mode ----------------------
// --------------------------------------------------------------
void CoherentMode::initialize_mesh(const std::shared_ptr<BaseScatterer> scatterer) {
    prepared_medium.reset();

    // this->apply_interface_transmission_to_fields(theta_field, phi_field);

    this->snell_interface.set_media(scatterer->medium->get_refractive_index(), this->medium->get_refractive_index());

    double theta_s_max = 0.0;
    double theta_s_min = 0.0;

    this->snell_interface.compute_snell_mapped_angle_bounds(this->numerical_aperture, this->cache_numerical_aperture, theta_s_max, theta_s_min);

    this->max_angle = theta_s_max;
    this->min_angle = theta_s_min;

    this->fibonacci_mesh = FibonacciMesh(this->sampling, this->max_angle, this->min_angle, this->phi_offset, this->gamma_offset, this->rotation);

    this->set_intrinsic_scalar_field(this->mode_field.get_unstructured(this->fibonacci_mesh.base_cartesian.x, this->fibonacci_mesh.base_cartesian.y));

    this->snell_interface.compute_fresnel_amplitude_transmission_on_mesh(this->fibonacci_mesh, this->interface_t_s, this->interface_t_p);
}

void CoherentMode::apply_scalar_field(std::vector<complex128> &field0, std::vector<complex128> &field1) const // Theta = Para
{
    for (size_t i = 0; i < field0.size(); i++) {
        field0[i] *= this->scalar_field[i];
        field1[i] *= this->scalar_field[i];
    }
}

template <typename T> inline void CoherentMode::apply_polarization_filter(T &coupling_theta, T &coupling_phi) const {
    if (this->polarization_filter.is_empty)
        return;

    double phi_polarization_filtering = std::norm(this->polarization_filter.jones_vector[0]), theta_polarization_filtering = std::norm(this->polarization_filter.jones_vector[1]);

    coupling_theta *= theta_polarization_filtering;
    coupling_phi *= phi_polarization_filtering;
}

std::vector<complex128> CoherentMode::get_structured_scalarfield(const size_t sampling) const {
    // Define the spatial extent (adjust as needed)
    const double xmin = -1.0;
    const double xmax = 1.0;
    const double ymin = -1.0;
    const double ymax = 1.0;

    std::vector<double> x_coords(sampling);
    std::vector<double> y_coords(sampling);
    const double dx = (xmax - xmin) / (sampling - 1);
    const double dy = (ymax - ymin) / (sampling - 1);

    for (size_t i = 0; i < sampling; ++i) {
        x_coords[i] = xmin + i * dx;
        y_coords[i] = ymin + i * dy;
    }

    // Generate structured meshgrid (flattened)
    std::vector<double> X_flat, Y_flat;
    X_flat.reserve(sampling * sampling);
    Y_flat.reserve(sampling * sampling);

    for (size_t j = 0; j < sampling; ++j) {
        for (size_t i = 0; i < sampling; ++i) {
            X_flat.push_back(x_coords[i]); // column (x)
            Y_flat.push_back(y_coords[j]); // row (y)
        }
    }

    // Compute unstructured field
    std::vector<complex128> output = this->mode_field.get_unstructured(X_flat, Y_flat);

    return output;
}

// ------------------------- Coupling Function -------------------------
double CoherentMode::get_coupling(std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source) {
    prepare_mesh(scatterer, source->wavelength);

    return this->mean_coupling ? this->get_coupling_mean(scatterer, source) : this->get_coupling_point(scatterer, source);
}

double CoherentMode::get_coupling_mean(std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source) {
    auto [elevation_field, azimuth_field] = scatterer->get_unstructured_farfields(this->fibonacci_mesh, 1.0, source);
    auto [horizontal_projection, vertical_projection] = project_farfields(this->fibonacci_mesh, elevation_field, azimuth_field);

    this->apply_scalar_field(horizontal_projection, vertical_projection);

    double coupling_theta = this->get_norm2_squared(horizontal_projection);
    double coupling_phi = this->get_norm2_squared(vertical_projection);

    this->apply_polarization_filter(coupling_theta, coupling_phi);

    return peak_field_to_irradiance_factor(*scatterer) * (coupling_theta + coupling_phi) * this->fibonacci_mesh.dOmega / this->fibonacci_mesh.Omega;
}

double CoherentMode::get_coupling_point(std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source) {
    auto [elevation_field, azimuth_field] = scatterer->get_unstructured_farfields(this->fibonacci_mesh, 1.0, source);
    auto [horizontal_projection, vertical_projection] = project_farfields(this->fibonacci_mesh, elevation_field, azimuth_field);

    this->apply_scalar_field(horizontal_projection, vertical_projection);

    double coupling_theta = this->get_norm1_squared(horizontal_projection);
    double coupling_phi = this->get_norm1_squared(vertical_projection);

    this->apply_polarization_filter(coupling_theta, coupling_phi);

    return peak_field_to_irradiance_factor(*scatterer) * (coupling_theta + coupling_phi) * this->fibonacci_mesh.dOmega;
}

// ------------------------- Integrating Sphere -------------------------
// ----------------------------------------------------------------------
void IntegratingSphere::initialize_mesh(const std::shared_ptr<BaseScatterer> scatterer) {
    prepared_medium.reset();
    // this->apply_interface_transmission_to_fields(theta_field, phi_field);

    // 4π acceptance: theta in [0, pi]
    this->max_angle = Constants::PI;
    this->min_angle = 0.0;

    this->fibonacci_mesh = FibonacciMesh(
        this->sampling, this->max_angle, this->min_angle, this->phi_offset, this->gamma_offset,
        0 // rotation
    );

    this->set_intrinsic_scalar_field(std::vector<complex128>(this->sampling, complex128(1.0, 0.0)));

    // Cache Fresnel coefficients on the 4π mesh if you want interface weighting
    this->snell_interface.set_media(this->medium->get_refractive_index(), this->medium->get_refractive_index());

    this->snell_interface.compute_fresnel_amplitude_transmission_on_mesh(this->fibonacci_mesh, this->interface_t_s, this->interface_t_p);
}

std::vector<complex128> IntegratingSphere::get_structured_scalarfield(const size_t sampling) const {
    return std::vector<complex128>(sampling * sampling, complex128(1.0, 0.0));
}

double IntegratingSphere::get_coupling(std::shared_ptr<BaseScatterer> scatterer, std::shared_ptr<BaseSource> source) {
    prepare_mesh(scatterer, source->wavelength);

    auto [theta_field, phi_field] = scatterer->get_unstructured_farfields(this->fibonacci_mesh, 1.0, source);

    double coupling = 0.0;

    for (size_t i = 0; i < theta_field.size(); ++i) {
        const complex128 weight = this->scalar_field.empty() ? complex128(1.0, 0.0) : this->scalar_field[i];

        coupling += std::norm(theta_field[i] * weight) + std::norm(phi_field[i] * weight);
    }

    if (!this->polarization_filter.is_empty) {
        printf("Applying filter");
        const double phi_w = std::norm(this->polarization_filter.jones_vector[0]);
        const double theta_w = std::norm(this->polarization_filter.jones_vector[1]);

        double sum_theta = 0.0;
        double sum_phi = 0.0;
        for (size_t i = 0; i < theta_field.size(); ++i) {
            sum_theta += std::norm(theta_field[i]);
            sum_phi += std::norm(phi_field[i]);
        }
        coupling = theta_w * sum_theta + phi_w * sum_phi;
    }

    printf("Raw coupling (before interface and constants): %e\n", coupling);
    return peak_field_to_irradiance_factor(*scatterer) * coupling * this->fibonacci_mesh.dOmega;
}
