#include "waves.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cluster {
namespace {
constexpr C I{0, 1};
constexpr double pi = 3.14159265358979323846;
constexpr C phases[] = {1., I, -1., -I};

double factorial(int n) {
    return std::tgamma(n + 1.);
}

// Racah sum. Only low orders are used by the dense interaction solver.
double wigner(int a, int b, int c, int m, int n, int p) {
    long double sum = 0;
    for (int z = std::max({0, b - c - m, a + n - c}); z <= std::min({a + b - c, a - m, b + n}); ++z)
        sum += (z % 2 ? -1.L : 1.L) / (factorial(z) * factorial(a + b - c - z) * factorial(a - m - z) * factorial(b + n - z) * factorial(c - b + m + z) * factorial(c - a - n + z));

    const double triangle = factorial(a + b - c) * factorial(a - b + c) * factorial(-a + b + c) / factorial(a + b + c + 1);
    return ((a - b - p) % 2 ? -1. : 1.) * sum * std::sqrt(triangle * factorial(a + m) * factorial(a - m) * factorial(b + n) * factorial(b - n) * factorial(c + p) * factorial(c - p));
}

// Conjugate scalar spherical harmonic with Condon-Shortley phase.
C harmonic(int l, int m, double cosine, double sine, double azimuth) {
    const int u = std::abs(m);
    double previous = 0, current = 1;
    for (int j = 1; j <= u; ++j)
        current *= -(2 * j - 1) * sine;

    for (int j = u + 1; j <= l; ++j) {
        const double next = ((2 * j - 1) * cosine * current - (j + u - 1) * previous) / (j - u);
        previous = current;
        current = next;
    }
    return (m < 0 && u % 2 ? -1. : 1.) * current * std::sqrt((2 * l + 1) * factorial(l - u) / (4 * pi * factorial(l + u))) * std::exp(-I * (m * azimuth));
}
} // namespace

Table radial(C z, int order, bool outgoing) {
    if (order < 1 || order > 100 || !std::isfinite(std::abs(z)) || std::abs(z) > 1e5 || std::abs(z.imag()) > 100 || (outgoing && z == C{}))
        throw std::invalid_argument("Invalid radial argument or order outside the supported range.");

    Table table(order + 1);
    if (z == C{}) {
        table[1][1] = 2. / 3.;
        return table;
    }

    // Downward recurrence for regular waves, normalized by the larger seed.
    const C j0 = std::sin(z) / z, j1 = (j0 - std::cos(z)) / z;
    const int depth = std::max(order, int(std::abs(z) + 6 * std::cbrt(std::abs(z)))) + 36;
    Vector j(depth + 2);
    j[depth] = 1.;
    for (int l = depth; l > 0; --l) {
        j[l - 1] = (2. * l + 1.) / z * j[l] - j[l + 1];
        if (std::abs(j[l - 1]) > 1e140)
            for (int t = l - 1; t <= std::min(depth, std::max(l + 1, order)); ++t)
                j[t] *= 1e-140;
    }

    const C norm = std::abs(j0) > std::abs(j1) ? j0 / j[0] : j1 / j[1];
    C previous = -I * std::exp(I * z) / z, current = previous * (1. / z - I);
    for (int n = 1; n <= order; ++n) {
        table[n][0] = j[n] * norm;
        table[n][1] = (j[n - 1] - double(n) * j[n] / z) * norm;
        if (outgoing) {
            table[n][2] = current;
            table[n][3] = previous - double(n) * current / z;
            const C next = (2. * n + 1.) * current / z - previous;
            previous = current;
            current = next;
        }
    }
    return table;
}

// For each order store regular/outgoing amplitudes for electric then magnetic parity.
std::vector<Table> layers(const std::vector<double> &radii, const Vector &indices, int order) {
    if (radii.empty() || radii.size() != indices.size() || order < 1 || order > 50)
        throw std::invalid_argument("Expected one index per spherical layer and order 1..50.");

    std::vector<Table> waves(radii.size() + 1, Table(order + 1, Radial{1., 0., 1., 0.}));
    for (size_t layer = 0; layer < radii.size(); ++layer) {
        const C a = indices[layer], b = layer + 1 < indices.size() ? indices[layer + 1] : 1.;
        if (!(radii[layer] > 0) || a == C{} || b == C{} || (layer && radii[layer] <= radii[layer - 1]))
            throw std::invalid_argument("Expected increasing positive radii and nonzero indices.");

        if (a == b) {
            waves[layer + 1] = waves[layer];
            continue;
        }

        const auto inner = radial(radii[layer] * a, order, layer != 0), outer = radial(radii[layer] * b, order, true);
        for (int n = 1; n <= order; ++n) {
            const auto &u = inner[n], &v = outer[n];
            for (int mode : {0, 2}) {
                const auto &w = waves[layer][n];
                const C value = (w[mode] * u[0] + w[mode + 1] * u[2]) * (mode ? 1. : a / b);
                const C slope = (w[mode] * u[1] + w[mode + 1] * u[3]) * (mode ? a / b : 1.);
                const C determinant = I / std::pow(radii[layer] * b, 2);
                waves[layer + 1][n][mode] = (value * v[3] - slope * v[2]) / determinant;
                waves[layer + 1][n][mode + 1] = (slope * v[0] - value * v[1]) / determinant;
            }
        }
    }

    for (int n = 1; n <= order; ++n)
        for (int mode : {0, 2}) {
            const C scale = waves.back()[n][mode];
            for (auto &wave : waves) {
                wave[n][mode] /= scale;
                wave[n][mode + 1] /= scale;
                if (!std::isfinite(std::abs(wave[n][mode])) || !std::isfinite(std::abs(wave[n][mode + 1])))
                    throw std::runtime_error("Layer matching overflow. Reduce order or index contrast.");
            }
        }
    return waves;
}

LinearSolution excite(const std::vector<Point> &centers, const Vector &incident, const Vector &response, int order) {
    if (order < 1 || order > 15 || centers.empty())
        throw std::invalid_argument("Dense cluster coupling supports orders 1..15.");

    const size_t stride = 2 * order * (order + 2), size = stride * centers.size();
    if (size > 2048 || incident.size() != size || response.size() != size)
        throw std::invalid_argument("Invalid mode arrays or more than 2048 coupled unknowns.");

    Vector matrix(size * size);
    for (size_t i = 0; i < size; ++i)
        matrix[i * size + i] = 1.;

    for (size_t target = 0; target < centers.size(); ++target)
        for (size_t source = 0; source < centers.size(); ++source) {
            if (target == source)
                continue;

            Point d;
            for (int i = 0; i < 3; ++i)
                d[i] = centers[target][i] - centers[source][i];

            const double r = std::hypot(d[0], d[1], d[2]);
            const auto h = radial(r, 2 * order, true);
            Vector kernel((2 * order + 1) * (2 * order + 1));
            for (int l = 0; l <= 2 * order; ++l)
                for (int q = -l; q <= l; ++q)
                    kernel[l * (l + 1) + q] = 4 * pi * phases[l % 4] * (l ? h[l][2] : -I * std::exp(I * r) / r) * harmonic(l, q, d[2] / r, std::hypot(d[0], d[1]) / r, std::atan2(d[1], d[0]));

            // Project the translated angular spectrum in the two helicities.
            // Even parity preserves T/P, odd parity exchanges them with opposite signs.
            for (int a = 1; a <= order; ++a)
                for (int b = 1; b <= order; ++b)
                    for (int l = std::abs(a - b); l <= a + b; ++l) {
                        const bool odd = (a + b + l) % 2;
                        const C factor = phases[(a - b + 64) % 4] * std::sqrt((2 * a + 1) * (2 * b + 1) * (2 * l + 1) / (4 * pi)) * wigner(a, b, l, 1, -1, 0) * (odd ? I : C(1.));
                        for (int m = -a; m <= a; ++m)
                            for (int n = std::max(-b, m - l); n <= std::min(b, m + l); ++n) {
                                const int q = m - n;
                                const C u = factor * (m % 2 ? 1. : -1.) * wigner(a, b, l, -m, n, q) * kernel[l * (l + 1) + q];
                                const size_t row = target * stride + 2 * (a * (a + 1) + m - 1), col = source * stride + 2 * (b * (b + 1) + n - 1);
                                matrix[row * size + col + odd] -= u * response[col + odd];
                                matrix[(row + 1) * size + col + !odd] -= (odd ? -u : u) * response[col + !odd];
                            }
                    }
        }
    return solve_linear_system(matrix, incident);
}
} // namespace cluster
