#pragma once
#include "base_set.h"
#include <experiment/material_set/material_set.h>
#include <single/scatterer/three_layer_sphere/three_layer_sphere.h>

class ThreeLayerSphereSet final : public ScattererSet {
public:
    using Lengths = std::array<std::vector<double>, 3>;
    using Layers = std::array<MaterialSet, 3>;
    static const std::vector<std::string> attributes;
    Lengths lengths;
    Layers layers;
    MediumSet medium;

    ThreeLayerSphereSet(Lengths lengths, Layers layers, MediumSet medium, bool sequential);

    void update_shape() override;

    std::shared_ptr<BaseScatterer> get_scatterer_by_index(size_t index) const override;

    std::shared_ptr<BaseScatterer> get_scatterer_by_index_sequential(size_t index) const override;

private:
    std::shared_ptr<BaseScatterer> make_particle(const std::vector<size_t> &indices) const;
};
