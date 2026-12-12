#pragma once
#include <raytracing/core.hpp>
#include <cmath>
#include <utility>
#include <vector>

namespace rt::detail {
    // Gauss-Legendre nodes and weights on [-1, 1].
    inline std::pair<std::vector<double>, std::vector<double>> gauss_legendre(std::size_t n) {
        std::vector<double> x(n), w(n);
        for (std::size_t i = 0; i < (n + 1) / 2; ++i) {
            double z = std::cos(pi * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5));
            double derivative = 0;
            for (int iteration = 0; iteration < 100; ++iteration) {
                double p0 = 1, p1 = 0;
                for (std::size_t k = 1; k <= n; ++k) {
                    const double p2 = p1;
                    p1 = p0;
                    p0 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p2) / static_cast<double>(k);
                }
                derivative = static_cast<double>(n) * (z * p0 - p1) / (z * z - 1.0);
                const double step = p0 / derivative;
                z -= step;
                if (std::abs(step) < 1e-15) break;
            }
            x[i] = -z;
            x[n - 1 - i] = z;
            w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * derivative * derivative);
        }
        return {x, w};
    }
} // namespace rt::detail
