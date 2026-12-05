#pragma once

#include <material/material.h>
#include <single/scatterer/base_scatterer/base_scatterer.h>
#include <utils/constants.h>

using complex128 = std::complex<double>;

class Sphere : public BaseScatterer {
public:
    double diameter;
    std::shared_ptr<BaseMaterial> material;
    inline static const std::vector<std::string> property_names = {
        "size_parameter", "cross_section", "g",      "g_with_farfields", "Qsca",     "Qext",
        "Qabs",           "Qback",         "Qratio", "Qforward",         "Qpr",      "Csca",
        "Cext",           "Cabs",          "Cback",  "Cratio",           "Cforward", "Cpr",
    };

    /**
     * @brief Constructs a Sphere scatterer with the given parameters.
     * @param diameter The diameter of the sphere.
     * @param material A shared pointer to the material of the sphere.
     * @param medium A shared pointer to the surrounding medium.
     * @param max_order The maximum order of the coefficients to compute.
     */
    Sphere(const double diameter, std::shared_ptr<BaseMaterial> material, std::shared_ptr<BaseMedium> medium,
           const size_t max_order = 0)
        : BaseScatterer(max_order, std::move(medium)), diameter(diameter), material(std::move(material)) {}

    /**
     * @brief Constructs a Sphere scatterer with the given parameters, using a constant medium.
     * @param diameter The diameter of the sphere.
     * @param material A shared pointer to the material of the sphere.
     * @param medium The refractive index of the surrounding medium.
     * @param max_order The maximum order of the coefficients to compute.
     */
    Sphere(const double diameter, std::shared_ptr<BaseMaterial> material, const double medium,
           const size_t max_order = 0)
        : Sphere(diameter, std::move(material), std::make_shared<ConstantMedium>(medium), max_order) {}

    /**
     * @brief Constructs a Sphere scatterer with the given parameters, using a constant material.
     * @param diameter The diameter of the sphere.
     * @param material The refractive index of the sphere material.
     * @param medium A shared pointer to the surrounding medium.
     * @param max_order The maximum order of the coefficients to compute.
     */
    Sphere(const double diameter, const complex128 material, std::shared_ptr<BaseMedium> medium,
           const size_t max_order = 0)
        : Sphere(diameter, std::make_shared<ConstantMaterial>(material), std::move(medium), max_order) {}

    /**
     * @brief Constructs a Sphere scatterer with the given parameters, using constant material and medium.
     * @param diameter The diameter of the sphere.
     * @param material The refractive index of the sphere material.
     * @param medium The refractive index of the surrounding medium.
     * @param max_order The maximum order of the coefficients to compute.
     */
    Sphere(const double diameter, const complex128 material, const double medium, const size_t max_order = 0)
        : Sphere(diameter, std::make_shared<ConstantMaterial>(material), std::make_shared<ConstantMedium>(medium),
                 max_order) {}

    void init(const std::shared_ptr<BaseSource> &source, size_t _max_order = 0) override;

    /**
     * @brief Computes the size parameter for the sphere.
     * The size parameter is defined as (wavenumber * diameter / 2) * medium_refractive_index.
     */
    void compute_size_parameter(const std::shared_ptr<BaseSource> &source) override;

    /**
     * @brief Computes the cross-sectional area of the sphere.
     * This is calculated as π * (diameter / 2)².
     */
    void compute_cross_section() override;

    /**
     * @brief Computes the coefficients an and bn for a sphere.
     * @param _max_order The maximum order of the coefficients to compute.
     */
    void compute_an_bn(const size_t max_order = 0) override;

    /**
     * @brief Computes the coefficients cn and dn for a sphere.
     * @param _max_order The maximum order of the coefficients to compute.
     */
    void compute_cn_dn(const size_t max_order = 0) override;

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
    std::pair<std::vector<complex128>, std::vector<complex128>>
    compute_s1s2(const std::vector<double> &phi) const override;
    std::pair<std::vector<complex128>, std::vector<complex128>>
    compute_illuminated_s1s2(const std::vector<double> &phi, const BaseSource *illumination) const override;

    /**
     * @brief Computes the near-field electromagnetic fields for a sphere.
     * @param x A vector of x-coordinates where the fields are computed.
     * @param y A vector of y-coordinates where the fields are computed.
     * @param z A vector of z-coordinates where the fields are computed.
     * @param field_type The type of field to compute (e.g., "E", "H").
     * @param radius The radius of the sphere.
     * @return A vector of complex128 values representing the near-field electromagnetic fields.
     */
    std::vector<complex128> get_total_nearfields(const std::vector<double> &x, const std::vector<double> &y,
                                                 const std::vector<double> &z, const std::string &field_type,
                                                 const std::shared_ptr<BaseSource> &source) override;

    std::vector<complex128> get_scattered_nearfields(const std::vector<double> &x, const std::vector<double> &y,
                                                     const std::vector<double> &z, const std::string &field_type,
                                                     const std::shared_ptr<BaseSource> &source) override;

public:
    std::string properties_table(int precision) const override;

private:
    std::pair<std::vector<complex128>, std::vector<complex128>>
    compute_displaced_farfields(const std::vector<double> &phi, const std::vector<double> &theta, double radius,
                                const std::shared_ptr<Gaussian> &beam) const override;
};
