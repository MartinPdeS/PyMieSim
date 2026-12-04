#include "gauss_legendre.h"
#include <cmath>
#include <stdexcept>

std::pair<std::vector<double>, std::vector<double>> legendre(size_t order) {
    if (order == 0)
        throw std::invalid_argument("quadrature order must be positive");
    std::vector<double> nodes(order), weights(order);
    const double pi = std::acos(-1.0);
    for (size_t i = 0; i < (order + 1) / 2; ++i) {
        double x = std::cos(pi * (static_cast<double>(i) + 0.75) / (static_cast<double>(order) + 0.5));
        for (size_t iteration = 0; iteration < 100; ++iteration) {
            double p0 = 1.0, p1 = x;
            for (size_t degree = 2; degree <= order; ++degree) {
                double p2 = ((2.0 * degree - 1.0) * x * p1 - (degree - 1.0) * p0) / degree;
                p0 = p1;
                p1 = p2;
            }
            double derivative = static_cast<double>(order) * (p0 - x * p1) / (1.0 - x * x);
            double next = x - p1 / derivative;
            if (std::abs(next - x) < 1e-15) {
                x = next;
                break;
            }
            x = next;
        }
        double p0 = 1.0, p1 = x;
        for (size_t degree = 2; degree <= order; ++degree) {
            double p2 = ((2.0 * degree - 1.0) * x * p1 - (degree - 1.0) * p0) / degree;
            p0 = p1;
            p1 = p2;
        }
        double derivative = static_cast<double>(order) * (p0 - x * p1) / (1.0 - x * x);
        double weight = 2.0 / ((1.0 - x * x) * derivative * derivative);
        nodes[i] = -x;
        nodes[order - 1 - i] = x;
        weights[i] = weight;
        weights[order - 1 - i] = weight;
    }
    return {nodes, weights};
}
