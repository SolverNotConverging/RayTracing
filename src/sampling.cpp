#include <raytracing/channel.hpp>
#include <unsupported/Eigen/FFT>
#include <limits>
#include <stdexcept>

namespace rt {
    SampledCIR to_cir(const std::vector<double> &f, const std::vector<Complex> &values,
                      const SamplingOptions &options) {
        const auto count = f.size(), n = options.nfft ? options.nfft : count;
        const auto &w = options.window;
        if (count < 2 || count != values.size() || (!w.empty() && count != w.size()) ||
            n < count || n > std::numeric_limits<int>::max())
            throw std::invalid_argument("Invalid frequency, response, window or FFT length");
        const double df = (f.back() - f.front()) / (count - 1);
        const double center = f[count / 2], ref = options.referenceHz.value_or(center);
        const double origin = options.timeOriginS;
        if (!(df > 0 && std::isfinite(1 / df) && std::isfinite(ref) && std::isfinite(origin)))
            throw std::invalid_argument("Invalid frequency spacing or delay reference");
        const double tolerance = 1e-9 * df + 8 * std::numeric_limits<double>::epsilon() * f.back();
        std::vector<Complex> bins(n);
        double sum = 0;
        for (std::size_t i = 0; i < count; ++i) {
            const double weight = w.empty() ? 1. : w[i];
            if (!(f[i] > 0 && std::isfinite(f[i]) && std::isfinite(weight) && weight >= -1e-14 &&
                  std::isfinite(std::abs(values[i]))) ||
                (i && (f[i] <= f[i - 1] || std::abs(f[i] - f[i - 1] - df) > tolerance)))
                throw std::invalid_argument("Expected finite values on an increasing uniform grid in Hz");
            sum += weight;
            // Keep offsets relative to the original centre tone even for odd-to-even padding.
            bins[(i + n - count / 2) % n] = values[i] * weight * std::polar(1., -2 * pi * (f[i] - center) * origin);
        }
        if (!std::isfinite(sum) || sum <= 0) throw std::invalid_argument("Window has invalid coherent gain");
        double scale;
        if (options.normalization == "peak") scale = 1. / sum;
        else if (options.normalization == "convolution") scale = 1. / n;
        else if (options.normalization == "continuous") scale = df;
        else if (options.normalization == "energy") scale = 1. / std::sqrt(double(n));
        else throw std::invalid_argument("Unknown CIR normalization");

        SampledCIR result{{}, {}, ref, 1 / df, options.normalization};
        Eigen::FFT<double> fft;
        fft.fwd(result.samples, bins); // exp(-i omega t) for positive propagation phase
        result.delayS.resize(n);
        for (std::size_t i = 0; i < n; ++i) {
            const double t = origin + (double(i) / n) / df;
            result.delayS[i] = t;
            result.samples[i] *= std::polar(scale, -2 * pi * (center - ref) * t);
        }
        return result;
    }
} // namespace rt
