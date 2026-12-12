#include <raytracing/raytracing.hpp>
#include <iostream>

int main() {
    rt::Scene scene;
    scene.add(rt::Rectangle{{1,0,0}, rt::Vec3::UnitY(), rt::Vec3::UnitZ(), .25, .4}, rt::Material::pec());
    scene.add(rt::Rectangle{{1,1.4,0}, rt::Vec3::UnitX(), rt::Vec3::UnitZ(), 1.5, 1}, rt::Material::pec());
    const rt::Transmitter tx{{0,0,0}};
    const rt::Receiver rx{{2,0,0}};
    std::vector<double> tones;
    for (int i = -128; i < 128; ++i) tones.push_back(10e9 + i * 4e6);
    rt::SolverConfig cfg;
    cfg.maxReflections = cfg.maxDiffractions = 1;
    const auto h = rt::solve_spectrum(rt::compile_scene(scene), tx, rx, cfg, tones);
    for (std::size_t i = 0; i < h.delays.size(); ++i)
        std::cout << h.kinds[i] << " " << h.delays[i] * 1e9 << " ns " << h.contributions[256*i+128] << '\n';
    rt::SamplingOptions sampling;
    sampling.nfft = 1024;
    for (int i = 0; i < 256; ++i) sampling.window.push_back(.5 - .5 * std::cos(2 * rt::pi * i / 255));
    const auto cir = rt::to_cir(h, sampling);
    std::cout << "CIR period " << cir.periodS * 1e9 << " ns\n";

    const auto sphere = rt::PointTarget::from_rcs({6,0,0}, 1., rt::pi/4);
    const auto echo = rt::radar_echo(tx, rt::Receiver{tx.position}, sphere, tones);
    std::cout << "Free-space monostatic range " << echo.delayS * rt::speedOfLight / 2 << " m\n";
}
