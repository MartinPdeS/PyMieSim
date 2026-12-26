#include "linear_system.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace cluster {

LinearSolution solve_linear_system(const std::vector<std::complex<double>> &matrix, const std::vector<std::complex<double>> &right_hand_side) {
    using Complex = std::complex<double>;
    const size_t dimension = right_hand_side.size();

    if (!dimension || dimension > std::numeric_limits<size_t>::max() / dimension || matrix.size() != dimension * dimension)
        throw std::invalid_argument("Expected a nonempty square matrix and a matching right-hand side.");

    for (const auto value : matrix)
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
            throw std::invalid_argument("Matrix entries must be finite.");

    for (const auto value : right_hand_side)
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
            throw std::invalid_argument("Right-hand-side entries must be finite.");

    std::vector<Complex> factors = matrix;
    std::vector<Complex> solution = right_hand_side;

    for (size_t column = 0; column < dimension; ++column) {
        size_t pivot = column;

        for (size_t row = column + 1; row < dimension; ++row)
            if (std::abs(factors[row * dimension + column]) > std::abs(factors[pivot * dimension + column]))
                pivot = row;

        if (std::abs(factors[pivot * dimension + column]) == 0.)
            throw std::runtime_error("The linear system is singular.");

        if (pivot != column) {
            for (size_t entry = 0; entry < dimension; ++entry)
                std::swap(factors[pivot * dimension + entry], factors[column * dimension + entry]);

            std::swap(solution[pivot], solution[column]);
        }

        for (size_t row = column + 1; row < dimension; ++row) {
            const Complex multiplier = factors[row * dimension + column] / factors[column * dimension + column];
            factors[row * dimension + column] = 0.;

            for (size_t entry = column + 1; entry < dimension; ++entry)
                factors[row * dimension + entry] -= multiplier * factors[column * dimension + entry];

            solution[row] -= multiplier * solution[column];
        }
    }

    for (size_t row = dimension; row-- > 0;) {
        for (size_t column = row + 1; column < dimension; ++column)
            solution[row] -= factors[row * dimension + column] * solution[column];

        solution[row] /= factors[row * dimension + row];

        if (!std::isfinite(solution[row].real()) || !std::isfinite(solution[row].imag()))
            throw std::runtime_error("The linear solution is outside the numerical range.");
    }

    double matrix_norm = 0., solution_norm = 0., right_norm = 0., residual_norm = 0.;

    for (size_t row = 0; row < dimension; ++row) {
        Complex residual = -right_hand_side[row];
        double row_norm = 0.;

        for (size_t column = 0; column < dimension; ++column) {
            residual += matrix[row * dimension + column] * solution[column];
            row_norm += std::abs(matrix[row * dimension + column]);
        }

        matrix_norm = std::max(matrix_norm, row_norm);
        solution_norm = std::max(solution_norm, std::abs(solution[row]));
        right_norm = std::max(right_norm, std::abs(right_hand_side[row]));
        residual_norm = std::max(residual_norm, std::abs(residual));
    }

    const double scale = matrix_norm * solution_norm + right_norm;
    if (!std::isfinite(scale) || !std::isfinite(residual_norm))
        throw std::runtime_error("The residual calculation is outside the numerical range.");

    return {std::move(solution), scale == 0. ? 0. : residual_norm / scale};
}

} // namespace cluster
