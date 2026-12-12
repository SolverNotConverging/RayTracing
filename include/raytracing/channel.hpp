#pragma once
#include "solver.hpp"

namespace rt {
    struct SpectrumOptions {
        // matched_port: dimensionless power-wave ratio, field: projected E.
        std::string output = "matched_port";
        int threads = 0; // 0: choose automatically, 1: serial
        std::string backend = "cpu"; // cpu, cuda or auto
    };

    struct Spectrum {
        std::vector<double> frequenciesHz, delays;
        std::vector<std::size_t> pathIds; // indices in result.paths
        std::vector<std::string> kinds, warnings;
        std::vector<Complex> values;
        // Path-major, then frequency, then component (raw E in V/m).
        std::vector<Complex> contributions, fields;
        std::string backend, output;
        SimulationResult result; // original single-frequency geometry snapshot
    };

    bool cuda_available();

    struct SamplingOptions {
        std::vector<double> window; // empty for rectangular
        std::size_t nfft = 0; // 0 uses the number of measured tones
        double timeOriginS = 0;
        std::optional<double> referenceHz; // default is tone N/2
        std::string normalization = "peak"; // peak, energy, convolution or continuous
    };

    struct SampledCIR {
        std::vector<double> delayS;
        std::vector<Complex> samples;
        double referenceHz, periodS;
        std::string normalization;
    };

    // One periodic record. Requires uniformly spaced increasing frequencies.
    SampledCIR to_cir(const std::vector<double> &frequenciesHz, const std::vector<Complex> &values,
                      const SamplingOptions &options = {});
    inline SampledCIR to_cir(const Spectrum &h, const SamplingOptions &options = {}) {
        return to_cir(h.frequenciesHz, h.values, options);
    }

    // Evaluate the ungrouped geometry with new antennas at identical positions.
    Spectrum evaluate_spectrum(const SimulationResult &geometry, const Transmitter &tx, const Receiver &rx,
                               const std::vector<double> &frequenciesHz, const SpectrumOptions &options = {});
    Spectrum solve_spectrum(const CompiledScene &scene, const Transmitter &tx, const Receiver &rx,
                            const SolverConfig &config, const std::vector<double> &frequenciesHz,
                            const SpectrumOptions &options = {});
    Spectrum solve_spectrum(const Scene &scene, const Transmitter &tx, const Receiver &rx,
                            const SolverConfig &config, const std::vector<double> &frequenciesHz,
                            const SpectrumOptions &options = {});

    // Exact spectrum of frozen carrier taps. Offsets may be negative.
    std::string frozen_backend(const std::string &backend, std::size_t paths, std::size_t tones);
    std::vector<Complex> frozen_response(const std::vector<double> &delays, const std::vector<Complex> &coefficients,
                                         const std::vector<double> &offsetsHz, const std::string &backend = "cpu",
                                         int threads = 0);

    bool visible(const CompiledScene &scene, const Vec3 &a, const Vec3 &b, double tolerance = 1e-8);
} // namespace rt
