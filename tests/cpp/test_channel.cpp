#include <raytracing/channel.hpp>
#include <iostream>
#include <cmath>

using namespace rt;
int main() try {
    const Transmitter tx{Vec3::Zero()};
    const Receiver rx{Vec3(1,0,0)};
    std::vector<double> f;
    for (int i=0; i<128; ++i) f.push_back(10e9+2e6*i);
    Scene s;
    const auto los = solve_spectrum(s,tx,rx,{},f);
    for (std::size_t i=0; i<f.size(); ++i) {
        const Complex expected = std::polar(speedOfLight/(4*pi*f[i]),2*pi*f[i]/speedOfLight);
        if (std::abs(los.values[i]-expected)>1e-13) throw std::runtime_error("Friis or phase failed");
    }
    s.add(Rectangle{{2,0,0},Vec3::UnitY(),Vec3::UnitZ(),3,3},Material::dielectric({4,.1},.5));
    auto cfg = SolverConfig{};
    cfg.maxDiffractions = 1;
    const auto reference = solve_spectrum(s,tx,rx,cfg,f,{"field",1});
    const auto threaded = evaluate_spectrum(reference.result,tx,rx,f,{"field",4});
    if (reference.values != threaded.values) throw std::runtime_error("Non-deterministic spectrum");
    for (std::size_t i=0; i<f.size(); ++i) {
        cfg.frequencyHz = f[i];
        auto one = solve(s,tx,rx,cfg);
        if (std::abs(frequency_response(one.impulseResponse)-reference.values[i])>1e-10)
            throw std::runtime_error("Difference from fresh solve");
    }
    const auto h = frozen_response({0,.25},{1.,2.},{0,1});
    if (std::abs(h[0]-3.)>1e-14 || std::abs(h[1]-Complex(1,2))>1e-14)
        throw std::runtime_error("Frozen spectrum");
    if (cuda_available()) {
        const auto gpu = evaluate_spectrum(reference.result,tx,rx,f,{"field",1,"cuda"});
        for (std::size_t i=0; i<f.size(); ++i)
            if (std::abs(gpu.values[i]-reference.values[i])>1e-10) throw std::runtime_error("GPU mismatch");
    }
    std::cout << "Wideband channel tests passed\n";
} catch(const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
