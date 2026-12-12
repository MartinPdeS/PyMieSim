#pragma once
#include "coated_sphere.h"

class CoreShell : public CoatedSphere {
public:
    double core_diameter;
    double shell_thickness;
    double total_diameter;
    std::shared_ptr<BaseMaterial> core_material;
    std::shared_ptr<BaseMaterial> shell_material;
    double x_core;
    double x_shell;

    // Internal coated-sphere expansion coefficients.  The shell has a
    // regular and an irregular coefficient for each TE/TM family.
    std::vector<complex128> shell_m_regular, shell_m_irregular;
    std::vector<complex128> shell_n_regular, shell_n_irregular;

    /**
     * @brief Constructs a CoreShell object.
     * @param core_diameter The diameter of the core.
     * @param shell_thickness The thickness of the shell.
     * @param core_material The material of the core.
     * @param shell_material The material of the shell.
     * @param medium_material The material of the medium.
     * @param max_order The maximum order of the scattering coefficients (default is 0, which means it will be
     * computed).
     * @param compute_c_d Whether to compute the cn and dn coefficients (default is false).
     */
    CoreShell(double _core_diameter, double _shell_thickness, std::shared_ptr<BaseMaterial> _core_material,
              std::shared_ptr<BaseMaterial> _shell_material, std::shared_ptr<BaseMedium> _medium, size_t _max_order = 0)
        : CoatedSphere(_max_order, std::move(_medium)), core_diameter(_core_diameter),
          shell_thickness(_shell_thickness), total_diameter(_core_diameter + _shell_thickness),
          core_material(std::move(_core_material)), shell_material(std::move(_shell_material)) {}

    /**
     * @brief Constructs a CoreShell object with constant core and shell materials.
     * @param _core_diameter The diameter of the core.
     * @param _shell_thickness The thickness of the shell.
     * @param _core_material The material of the core.
     * @param _shell_material The material of the shell.
     * @param _medium The material of the medium.
     * @param _max_order The maximum order of the scattering coefficients (default is 0, which means it will be
     * computed).
     */
    CoreShell(double _core_diameter, double _shell_thickness, std::shared_ptr<BaseMaterial> _core_material,
              std::shared_ptr<BaseMaterial> _shell_material, double _medium, size_t _max_order = 0)
        : CoreShell(_core_diameter, _shell_thickness, std::move(_core_material), std::move(_shell_material),
                    std::make_shared<ConstantMedium>(_medium), _max_order) {}

    /**
     * @brief Constructs a CoreShell object with constant core material and shell material.
     * @param _core_diameter The diameter of the core.
     * @param _shell_thickness The thickness of the shell.
     * @param _core_material The material of the core.
     * @param _shell_material The material of the shell.
     * @param _medium The material of the medium.
     * @param _max_order The maximum order of the scattering coefficients (default is 0, which means it will be
     * computed).
     */
    CoreShell(double _core_diameter, double _shell_thickness, std::shared_ptr<BaseMaterial> _core_material,
              const complex128 _shell_material, double _medium, size_t _max_order = 0)
        : CoreShell(_core_diameter, _shell_thickness, std::move(_core_material),
                    std::make_shared<ConstantMaterial>(_shell_material), std::make_shared<ConstantMedium>(_medium),
                    _max_order) {}

    /**
     * @brief Constructs a CoreShell object with constant core material and shell material.
     * @param _core_diameter The diameter of the core.
     * @param _shell_thickness The thickness of the shell.
     * @param _core_material The material of the core.
     * @param _shell_material The material of the shell.
     * @param _medium The material of the medium.
     * @param _max_order The maximum order of the scattering coefficients (default is 0, which means it will be
     * computed).
     */
    CoreShell(double _core_diameter, double _shell_thickness, const complex128 _core_material,
              const complex128 _shell_material, double _medium, size_t _max_order = 0)
        : CoreShell(_core_diameter, _shell_thickness, std::make_shared<ConstantMaterial>(_core_material),
                    std::make_shared<ConstantMaterial>(_shell_material), std::make_shared<ConstantMedium>(_medium),
                    _max_order) {}

    /**
     * @brief Constructs a CoreShell object with constant core material and shell material.
     * @param _core_diameter The diameter of the core.
     * @param _shell_thickness The thickness of the shell.
     * @param _core_material The material of the core.
     * @param _shell_material The material of the shell.
     * @param _medium The material of the medium.
     * @param _max_order The maximum order of the scattering coefficients (default is 0, which means it will be
     * computed).
     */
    CoreShell(double _core_diameter, double _shell_thickness, const complex128 _core_material,
              const complex128 _shell_material, std::shared_ptr<BaseMedium> _medium, size_t _max_order = 0)
        : CoreShell(_core_diameter, _shell_thickness, std::make_shared<ConstantMaterial>(_core_material),
                    std::make_shared<ConstantMaterial>(_shell_material), _medium, _max_order) {}

    /**
     * @brief Constructs a CoreShell object with constant core material and shell material.
     * @param _core_diameter The diameter of the core.
     * @param _shell_thickness The thickness of the shell.
     * @param _core_material The material of the core.
     * @param _shell_material The material of the shell.
     * @param _medium The material of the medium.
     * @param _max_order The maximum order of the scattering coefficients (default is 0, which means it will be
     * computed).
     */
    CoreShell(double _core_diameter, double _shell_thickness, const complex128 _core_material,
              std::shared_ptr<BaseMaterial> _shell_material, std::shared_ptr<BaseMedium> _medium, size_t _max_order = 0)
        : CoreShell(_core_diameter, _shell_thickness, std::make_shared<ConstantMaterial>(_core_material),
                    _shell_material, _medium, _max_order) {}

    /**
     * @brief Constructs a CoreShell object with constant core material and shell material.
     * @param _core_diameter The diameter of the core.
     * @param _shell_thickness The thickness of the shell.
     * @param _core_material The material of the core.
     * @param _shell_material The material of the shell.
     * @param _medium The material of the medium.
     * @param _max_order The maximum order of the scattering coefficients (default is 0, which means it will be
     * computed).
     */
    CoreShell(double _core_diameter, double _shell_thickness, std::shared_ptr<BaseMaterial> _core_material,
              const complex128 _shell_material, std::shared_ptr<BaseMedium> _medium, size_t _max_order = 0)
        : CoreShell(_core_diameter, _shell_thickness, _core_material,
                    std::make_shared<ConstantMaterial>(_shell_material), _medium, _max_order) {}

    /**
     * @brief Constructs a CoreShell object with constant core material and shell material.
     * @param _core_diameter The diameter of the core.
     * @param _shell_thickness The thickness of the shell.
     * @param _core_material The material of the core.
     * @param _shell_material The material of the shell.
     * @param _medium The material of the medium.
     * @param _max_order The maximum order of the scattering coefficients (default is 0, which means it will be
     * computed).
     */
    CoreShell(double _core_diameter, double _shell_thickness, const complex128 _core_material,
              std::shared_ptr<BaseMaterial> _shell_material, const double _medium, size_t _max_order = 0)
        : CoreShell(_core_diameter, _shell_thickness, std::make_shared<ConstantMaterial>(_core_material),
                    _shell_material, std::make_shared<ConstantMedium>(_medium), _max_order) {}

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
     * @brief Computes the near-field electromagnetic fields for a sphere.
     * @param x A vector of x-coordinates where the fields are computed.
     * @param y A vector of y-coordinates where the fields are computed.
     * @param z A vector of z-coordinates where the fields are computed.
     * @param field_type The type of field to compute (e.g., "E", "H").
     * @return A vector of complex128 values representing the near-field electromagnetic fields.
     * @note This method uses the multipole expansion with vector spherical harmonics to compute the
     * near-field electromagnetic fields inside and near the sphere.
     * The internal fields (r < radius) are computed using cn and dn coefficients, while
     * external fields (r > radius) use an and bn coefficients.
     */
    std::vector<complex128> get_total_nearfields(const std::vector<double> &, const std::vector<double> &,
                                                 const std::vector<double> &, const std::string &,
                                                 const std::shared_ptr<BaseSource> &) override;

    std::vector<complex128> get_scattered_nearfields(const std::vector<double> &, const std::vector<double> &,
                                                     const std::vector<double> &, const std::string &,
                                                     const std::shared_ptr<BaseSource> &) override;

private:
    /**
     * @brief Applies the medium refractive index to the core and shell refractive indices and diameters.
     */
    void apply_medium();

public:
    std::string properties_table(int precision) const override;
};

// -
