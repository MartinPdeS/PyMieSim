#pragma once

#include <single/scatterer/base_scatterer/base_scatterer.h>
#include <span>

namespace mueller {
constexpr size_t components = 4;

// Input angles are scattering angles in radians. Output is angle-major
// (M11, M12, M33, M34) with one contiguous block per configuration.
void evaluate(const BaseScatterer &scatterer, const BaseSource &source, const std::vector<double> &angles, const std::string &normalization, std::span<double> output);
} // namespace mueller
