#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <single/scatterer/cluster/linear_system.h>
#include <stdexcept>
#include <vector>

int main() {
    using Complex = std::complex<double>;

    try {
        // Requires a row pivot. The exact complex solution is (1+i, 2-i).
        const std::vector<Complex> matrix{{0., 0.}, {1., 1.}, {2., -1.}, {1., 0.}};
        const std::vector<Complex> expected{{1., 1.}, {2., -1.}};
        const std::vector<Complex> rhs{matrix[1] * expected[1], matrix[2] * expected[0] + matrix[3] * expected[1]};
        const auto result = cluster::solve_linear_system(matrix, rhs);

        if (std::abs(result.values[0] - expected[0]) > 1e-14 || std::abs(result.values[1] - expected[1]) > 1e-14 || result.relative_residual > 1e-14)
            throw std::runtime_error("Complex pivoting solution failed.");

        const auto zero = cluster::solve_linear_system({1., 0., 0., 1.}, {0., 0.});
        if (zero.relative_residual != 0. || zero.values != std::vector<Complex>(2))
            throw std::runtime_error("Zero right hand side failed.");

        // A small residual alone does not establish a small forward error.
        const auto ill_conditioned = cluster::solve_linear_system({1., 0., 0., 1e-8}, {1., 1e-8});
        if (std::abs(ill_conditioned.values[1] - Complex{1., 0.}) > 1e-14 || ill_conditioned.relative_residual > 1e-14)
            throw std::runtime_error("Ill-conditioned manufactured solution failed.");
        const std::vector<Complex> incorrect{1., 0.};
        const double misleading_residual = std::abs(1e-8 * incorrect[1] - 1e-8);
        const double missing_solution_error = std::abs(incorrect[1] - ill_conditioned.values[1]);
        if (!(misleading_residual < 1e-7 && missing_solution_error > 0.5))
            throw std::runtime_error("Residual and forward error must remain distinct.");

        bool singular = false;
        try {
            cluster::solve_linear_system({1., 2., 2., 4.}, {1., 2.});
        } catch (const std::runtime_error &) {
            singular = true;
        }
        if (!singular)
            throw std::runtime_error("Singular system was not rejected.");

        bool invalid = false;
        try {
            cluster::solve_linear_system({std::numeric_limits<double>::quiet_NaN()}, {1.});
        } catch (const std::invalid_argument &) {
            invalid = true;
        }
        if (!invalid)
            throw std::runtime_error("Nonfinite matrix was not rejected.");
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
