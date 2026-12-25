#pragma once

#include <material/material.h>
#include <single/scatterer/base_scatterer/base_scatterer.h>
#include <span>

using complex128 = std::complex<double>;

struct ShellExpansion {
    double radius;
    complex128 index;
    const std::vector<complex128> &m_regular, &m_second, &n_regular, &n_second;
    bool outgoing;
};

class CoatedSphere : public BaseScatterer {
public:
    using BaseScatterer::BaseScatterer;

    inline static const std::vector<std::string> property_names = {"size_parameter", "cross_section", "g", "g_with_farfields", "Qsca", "Qext", "Qabs", "Qback", "Qratio", "Qforward", "Qpr", "Csca", "Cext", "Cabs", "Cback", "Cratio", "Cforward", "Cpr"};

    /**
     * @brief Computes the scattering efficiency Qsca for a sphere.
     * @return The scattering efficiency Qsca.
     */
    double get_Qsca() const override;

    /**
     * @brief Computes the extinction efficiency Qext for a sphere.
     * @return The extinction efficiency Qext.
     */
    double get_Qext() const override;

    /**
     * @brief Computes the backscattering efficiency Qback for a sphere.
     * @return The backscattering efficiency Qback.
     */
    double get_Qback() const override;

    /**
     * @brief Computes the forward scattering efficiency Qforward for a sphere.
     * @return The forward scattering efficiency Qforward.
     */
    double get_Qforward() const override;

    /**
     * @brief Computes the asymmetry factor g for a sphere.
     * @return The asymmetry factor g.
     */
    double get_g() const override;

    /**
     * @brief Computes the scattering amplitudes S1 and S2 for a sphere.
     * @param phi A vector of angles in radians at which to compute the scattering amplitudes.
     * @return A tuple containing two vectors: S1 and S2, which are the scattering amplitudes.
     */
    std::pair<std::vector<complex128>, std::vector<complex128>> compute_s1s2(const std::vector<double> &phi) const override;

    std::pair<std::vector<complex128>, std::vector<complex128>> compute_illuminated_s1s2(const std::vector<double> &phi, const BaseSource *illumination) const override;

protected:
    std::vector<complex128>
    evaluate_field(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source, bool scattered_only, double core_radius, complex128 core_index, std::span<const ShellExpansion> shells) const;
};
