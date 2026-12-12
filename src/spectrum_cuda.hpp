#pragma once
#include <complex>
#include <vector>

namespace rt::detail {
    bool device_available();
    // If fields is null, amplitudes are a read-only vector of frozen taps.
    void cuda_synthesize(const std::vector<double> &delays, const std::vector<double> &frequencies,
                         std::vector<std::complex<double>> &amplitudes, std::vector<std::complex<double>> *fields,
                         std::vector<std::complex<double>> &values);
}
