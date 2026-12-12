#include "mueller.h"
#include <algorithm>
#include <limits>
#include <single/scatterer/coreshell/coated_sphere.h>
#include <single/scatterer/coreshell/coreshell.h>
#include <single/scatterer/sphere/sphere.h>

void mueller::evaluate(const BaseScatterer &scatterer, const BaseSource &source, const std::vector<double> &angles, const std::string &normalization, std::span<double> output) {
    const auto *sphere = dynamic_cast<const Sphere *>(&scatterer);

    if (dynamic_cast<const Gaussian *>(&source) || (!sphere && !dynamic_cast<const CoatedSphere *>(&scatterer)))
        throw std::invalid_argument("Mueller matrices require a spherical particle with PlaneWave or GaussianPlaneWave illumination.");

    if (angles.empty() || output.size() % components || output.size() / components != angles.size())
        throw std::invalid_argument("Expected four Mueller elements per scattering angle.");

    const double medium_index = scatterer.medium->get_refractive_index(source.wavelength);
    const bool relative = normalization == "relative";
    double divisor = 1.;

    if (normalization == "differential_cross_section" || normalization == "phase_function") {
        const double k = source.wavenumber_vacuum * medium_index;
        divisor = k * k;

        if (normalization == "phase_function")
            divisor *= scatterer.get_Csca();
    } else if (!relative && normalization != "mie")
        throw std::invalid_argument("Unknown Mueller normalization: " + normalization);

    std::vector<double> elevations;
    elevations.reserve(angles.size());

    for (double angle : angles) {
        if (!(angle >= 0. && angle <= Constants::PI))
            throw std::invalid_argument("Scattering angles must lie between 0 and 180 degrees.");

        elevations.push_back(Constants::PI / 2. - angle);
    }

    // With no index contrast, roundoff in the legacy sphere solvers can
    // otherwise turn a zero field into an arbitrary normalized response.
    const auto *coating = dynamic_cast<const CoreShell *>(&scatterer);
    const bool matched = sphere && sphere->material->get_refractive_index() == medium_index;
    const bool matched_coating = coating && coating->core_material->get_refractive_index() == medium_index && (coating->shell_thickness == 0. || coating->shell_material->get_refractive_index() == medium_index);

    if (matched || matched_coating) {
        const bool undefined = relative || normalization == "phase_function";
        std::fill(output.begin(), output.end(), undefined ? std::numeric_limits<double>::quiet_NaN() : 0.);
        return;
    }

    const auto [perpendicular, parallel] = scatterer.compute_s1s2(elevations);

    for (size_t i = 0; i < angles.size(); ++i) {
        const double p = std::norm(parallel[i]);
        const double s = std::norm(perpendicular[i]);
        const double intensity = (p + s) / 2.;
        const double scale = relative ? intensity : divisor;
        const double factor = scale == 0. ? std::numeric_limits<double>::quiet_NaN() : 1. / scale;
        // V = -2 Im(E_parallel conj(E_perpendicular)), so M43 = -M34.
        const auto correlation = parallel[i] * std::conj(perpendicular[i]);
        output[components * i] = intensity * factor;
        output[components * i + 1] = (p - s) / 2. * factor;
        output[components * i + 2] = correlation.real() * factor;
        output[components * i + 3] = correlation.imag() * factor;
    }
}
