#include <raytracing/channel.hpp>
#include <algorithm>
#include "parallel.hpp"
#include <cmath>
#ifdef RAYTRACING_HAS_CUDA
#include "spectrum_cuda.hpp"
#endif

namespace rt {
bool cuda_available() {
#ifdef RAYTRACING_HAS_CUDA
    return detail::device_available();
#else
    return false;
#endif
}

bool visible(const CompiledScene &scene, const Vec3 &a, const Vec3 &b, double tolerance) {
    const double r = (b-a).norm();
    if (!(r > 0 && std::isfinite(r) && tolerance >= 0 && std::isfinite(tolerance)))
        throw std::invalid_argument("Visibility requires two distinct finite points and a nonnegative tolerance");
    return r <= 2*tolerance || !scene.occluded(a,(b-a)/r,tolerance,r-tolerance);
}

namespace {
    using detail::parallel_for;

    std::string choose(const std::string &backend, std::size_t paths, std::size_t tones) {
        if (backend == "auto")
            return paths && tones > 999999/paths && cuda_available() ? "cuda" : "cpu";
        if (backend == "cuda" && !cuda_available())
            throw std::runtime_error("CUDA unavailable. Build with RAYTRACING_ENABLE_CUDA=ON and use a CUDA device.");
        if (backend != "cpu" && backend != "cuda") throw std::invalid_argument("Expected cpu, cuda or auto backend");
        return backend;
    }

    void synthesize(const std::vector<double> &delays, const std::vector<double> &frequencies,
                    std::vector<Complex> &a, std::vector<Complex> *fields, std::vector<Complex> &values,
                    const std::string &backend, int threads) {
        const auto nf = frequencies.size();
        if (threads < 0) throw std::invalid_argument("Thread count must be nonnegative");
        values.assign(nf,0.);
        if (delays.empty() || !nf) return;
#ifdef RAYTRACING_HAS_CUDA
        if (backend == "cuda") {
            detail::cuda_synthesize(delays,frequencies,a,fields,values);
            return;
        }
#endif
        parallel_for(nf,threads,[&](std::size_t i) {
            Complex sum = 0, error = 0;
            for (std::size_t j=0; j<delays.size(); ++j) {
                const Complex phase = std::polar(1.,2*pi*std::remainder(delays[j]*frequencies[i],1.));
                const auto index = fields ? j*nf+i : j;
                const Complex tap = a[index]*phase;
                if (fields) {
                    a[index] = tap;
                    for (std::size_t p=3*index; p<3*index+3; ++p) (*fields)[p] *= phase;
                }
                const Complex corrected = tap-error, next = sum+corrected;
                error = (next-sum)-corrected;
                sum = next;
            }
            values[i] = sum;
        });
    }

    void validate_frequencies(const std::vector<double> &f) {
        if (f.empty() || std::any_of(f.begin(),f.end(),[](double x){return !(std::isfinite(x) && x > 0);}))
            throw std::invalid_argument("A sweep needs finite positive frequencies in Hz");
    }

    double aperture(const Antenna &a) {
        if (const auto *v = std::get_if<RectangularAperture>(&a.model)) return std::hypot(v->width,v->height);
        if (const auto *v = std::get_if<ThinWireDipole>(&a.model)) return v->length;
        return 0;
    }
}

std::string frozen_backend(const std::string &backend, std::size_t paths, std::size_t tones) {
    return choose(backend, paths, tones);
}

std::vector<Complex> frozen_response(const std::vector<double> &delays, const std::vector<Complex> &coefficients,
                                     const std::vector<double> &offsetsHz, const std::string &backend, int threads) {
    if (delays.size() != coefficients.size()) throw std::invalid_argument("Expected one coefficient per delay");
    for (std::size_t j=0; j<delays.size(); ++j)
        if (!std::isfinite(delays[j]) || !std::isfinite(coefficients[j].real()) || !std::isfinite(coefficients[j].imag()))
            throw std::invalid_argument("Nonfinite tap");
    for (double f : offsetsHz)
        if (!std::isfinite(f)) throw std::invalid_argument("Nonfinite frequency offset");
    std::vector<Complex> values, amplitudes = coefficients;
    synthesize(delays,offsetsHz,amplitudes,nullptr,values,choose(backend,delays.size(),offsetsHz.size()),threads);
    return values;
}

Spectrum evaluate_spectrum(const SimulationResult &geometry, const Transmitter &tx, const Receiver &rx,
                           const std::vector<double> &f, const SpectrumOptions &options) {
    validate_frequencies(f);
    if (tx.position != geometry.transmitter.position || rx.position != geometry.receiver.position)
        throw std::invalid_argument("Endpoint positions changed. Recompute path geometry.");
    if (options.output != "matched_port" && options.output != "field")
        throw std::invalid_argument("Output must be matched_port or field");
    Spectrum s;
    s.frequenciesHz = f;
    s.output = options.output;
    s.warnings = geometry.warnings;
    const auto &c = geometry.config;
    const auto &medium = c.background;
    const double referenceIndex = medium.index(c.frequencyHz).real();
    std::vector<double> phaseFrequencies;
    phaseFrequencies.reserve(f.size());
    for (double hz : f) {
        const auto index = medium.index(hz);
        if (index.imag() != 0) throw std::invalid_argument("Point-ray background must be lossless across the sweep");
        phaseFrequencies.push_back(hz*(index.real()/referenceIndex));
    }
    const double lambdaMin = speedOfLight/(referenceIndex * *std::max_element(phaseFrequencies.begin(),phaseFrequencies.end()));
    bool near = false;
    for (std::size_t i=0; i<geometry.paths.size(); ++i) {
        const auto &p = geometry.paths[i];
        if (!p.field) continue;
        s.pathIds.push_back(i);
        s.kinds.push_back(p.diffraction ? "diffraction" :
                          (p.refinement.geometry.reflections.empty() ? "direct" : "reflection"));
        s.delays.push_back(p.field->delay);
        const auto v = p.vertices();
        near = near || (v[1]-v.front()).norm() < 2*std::pow(aperture(tx.antenna),2)/lambdaMin ||
                       (v.back()-v[v.size()-2]).norm() < 2*std::pow(aperture(rx.antenna),2)/lambdaMin;
    }
    if (near) s.warnings.emplace_back("Antenna far-field approximation inside 2D^2/lambda");
    if (s.pathIds.size() < geometry.paths.size()) s.warnings.emplace_back("Excluded paths with unavailable fields");
    const std::size_t np = s.pathIds.size(), nf = f.size();
    // Full sweeps also return every path and E vector. The measured copy
    // cost favours CPU here. Frozen sums have their own crossover above.
    s.backend = options.backend == "auto" ? "cpu" : choose(options.backend,np,nf);
    if (np > s.fields.max_size()/3/nf) throw std::length_error("Spectrum is too large");
    s.contributions.resize(np*nf);
    s.fields.resize(3*np*nf);
    parallel_for(nf,options.threads,[&](std::size_t i) {
        const double hz = f[i];
        const double n = medium.index(hz).real();
        tx.antenna.validate(hz,medium);
        rx.antenna.validate(hz,medium);
        const FieldOptions fieldOptions{hz,medium,1.,false};
        // Tx rE normalized to sqrt(gain), Rx.receive already has sqrt(gain).
        const double gain = options.output == "matched_port" ?
            speedOfLight/(n*hz*4*pi)*std::sqrt(2*pi/(medium.impedance(hz).real()*tx.antenna.reference_power(hz,medium))) : 1;
        for (std::size_t j=0; j<np; ++j) {
            const auto &path = geometry.paths[s.pathIds[j]];
            const Vec3C source = tx.antenna.farfield(path.refinement.launchDirection,hz,medium);
            const auto field = path.diffraction ? diffracted_field(*path.diffraction,source,fieldOptions,
                                                                   geometry.scene.materials()) :
                reconstruct_field(path.refinement,path.spreading,source/c.spreading.referenceDistance,
                                  geometry.scene.materials(),fieldOptions);
            const auto idx = j*nf+i;
            for (int k=0; k<3; ++k) s.fields[3*idx+k] = field.field[k];
            s.contributions[idx] = gain*rx.antenna.receive(-field.arrivalDirection,field.field,hz,medium);
            if (!field.field.allFinite() || !std::isfinite(std::abs(s.contributions[idx])))
                throw std::runtime_error("Nonfinite path response");
        }
    });
    synthesize(s.delays,phaseFrequencies,s.contributions,&s.fields,s.values,s.backend,options.threads);
    s.result = geometry;
    return s;
}

Spectrum solve_spectrum(const CompiledScene &scene, const Transmitter &tx, const Receiver &rx,
                        const SolverConfig &config, const std::vector<double> &f, const SpectrumOptions &options) {
    validate_frequencies(f);
    auto c = config;
    c.frequencyHz = f.front();
    return evaluate_spectrum(solve_compiled(scene,tx,rx,c),tx,rx,f,options);
}

Spectrum solve_spectrum(const Scene &scene, const Transmitter &tx, const Receiver &rx, const SolverConfig &config,
                        const std::vector<double> &f, const SpectrumOptions &options) {
    return solve_spectrum(compile_scene(scene),tx,rx,config,f,options);
}
} // namespace rt
