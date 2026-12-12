#pragma once
#include <single/scatterer/coreshell/coated_sphere.h>

// Nonmagnetic concentric layers, ordered from the center outwards.
class ThreeLayerSphere final : public CoatedSphere {
public:
    using Materials = std::array<std::shared_ptr<BaseMaterial>, 3>;
    const std::array<double, 3> radii;
    const Materials materials;

    ThreeLayerSphere(double diameter, double inner, double outer, Materials materials, std::shared_ptr<BaseMedium> medium, size_t order = 0);

    void init(const std::shared_ptr<BaseSource> &source, size_t order = 0) override;

    void compute_size_parameter(const std::shared_ptr<BaseSource> &source) override;

    void compute_cross_section() override;

    void compute_an_bn(size_t order = 0) override;

    void compute_cn_dn(size_t order = 0) override;

    std::string properties_table(int precision) const override;

    std::vector<complex128> get_total_nearfields(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source) override;

    std::vector<complex128> get_scattered_nearfields(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z, const std::string &field_type, const std::shared_ptr<BaseSource> &source) override;

private:
    struct Expansion {
        std::vector<complex128> regular, outgoing;
    };

    std::array<Expansion, 2> magnetic, electric;
    std::array<complex128, 3> indices_at_wavelength{};
    const size_t requested_order;

    void solve(size_t order, bool internal);

    std::array<ShellExpansion, 2> shells() const;
};
