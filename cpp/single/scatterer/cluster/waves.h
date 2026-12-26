#pragma once
#include "linear_system.h"
#include <array>

namespace cluster {
using C = std::complex<double>;
using Vector = std::vector<C>;
using Point = std::array<double, 3>;
using Radial = std::array<C, 4>;
using Table = std::vector<Radial>;

Table radial(C z, int order, bool outgoing);

std::vector<Table> layers(const std::vector<double> &radii, const Vector &indices, int order);

LinearSolution excite(const std::vector<Point> &centers, const Vector &incident, const Vector &response, int order);
} // namespace cluster
