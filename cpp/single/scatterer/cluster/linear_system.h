#pragma once

#include <complex>
#include <vector>

namespace cluster {

struct LinearSolution {
    std::vector<std::complex<double>> values;
    double relative_residual;
};

// Solve a dense row-major complex system using partial pivoting. The inputs are
// not mutated. The residual is a backward-error indicator, not an error bound.
LinearSolution solve_linear_system(const std::vector<std::complex<double>> &matrix, const std::vector<std::complex<double>> &right_hand_side);

} // namespace cluster
