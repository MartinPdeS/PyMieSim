#include "three_layer_sphere_set.h"
#include <limits>

const std::vector<std::string> ThreeLayerSphereSet::attributes{"core_diameter", "inner_shell_thickness", "outer_shell_thickness", "core_material", "inner_shell_material", "outer_shell_material", "medium"};

ThreeLayerSphereSet::ThreeLayerSphereSet(Lengths sizes, Layers materials, MediumSet host, bool sequential) : ScattererSet(sequential), lengths(std::move(sizes)), layers(std::move(materials)), medium(std::move(host)) {
    for (size_t axis = 0; axis < lengths.size(); ++axis) {
        for (double value : lengths[axis])
            if (!std::isfinite(value) || value < 0 || (!axis && value == 0))
                throw std::invalid_argument("Invalid length for " + attributes[axis]);
    }

    update_shape();
}

void ThreeLayerSphereSet::update_shape() {
    shape = {lengths[0].size(), lengths[1].size(), lengths[2].size(), layers[0].size(), layers[1].size(), layers[2].size(), medium.size()};
    total_combinations = is_sequential ? shape.front() : 1;

    for (const size_t extent : shape) {
        if (!extent || (is_sequential && extent != total_combinations))
            throw std::invalid_argument("ThreeLayerSphereSet requires nonempty axes and equal lengths for paired rows.");

        if (!is_sequential) {
            if (total_combinations > std::numeric_limits<size_t>::max() / extent)
                throw std::length_error("ThreeLayerSphereSet grid is too large.");

            total_combinations *= extent;
        }
    }
}

std::shared_ptr<BaseScatterer> ThreeLayerSphereSet::make_particle(const std::vector<size_t> &indices) const {
    ThreeLayerSphere::Materials materials{layers[0][indices[3]]->clone(), layers[1][indices[4]]->clone(), layers[2][indices[5]]->clone()};
    auto particle = std::make_shared<ThreeLayerSphere>(lengths[0][indices[0]], lengths[1][indices[1]], lengths[2][indices[2]], std::move(materials), medium[indices[6]]->clone());
    particle->indices = indices;
    return particle;
}

std::shared_ptr<BaseScatterer> ThreeLayerSphereSet::get_scatterer_by_index(size_t index) const {
    return make_particle(calculate_indices(index));
}

std::shared_ptr<BaseScatterer> ThreeLayerSphereSet::get_scatterer_by_index_sequential(size_t index) const {
    return make_particle(std::vector<size_t>(shape.size(), index));
}
