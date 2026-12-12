#include <raytracing/radar.hpp>
#include <iostream>

using namespace rt;
int main() try {
    const Transmitter tx{Vec3::Zero()};
    const Receiver rx{Vec3(2, 0, 0)};
    const auto target = PointTarget::from_rcs({6, 0, 0}, 2., 0.7);
    const std::vector<double> f{9.98e9, 9.99e9, 10e9, 10.01e9, 10.02e9};
    const auto echo = radar_echo(tx, rx, target, f);
    if (!echo.visible || std::abs(echo.delayS - 10 / speedOfLight) > 1e-18)
        throw std::runtime_error("Bistatic delay failed");
    for (std::size_t i = 0; i < f.size(); ++i) {
        const double power = std::pow(speedOfLight / (f[i] * 6 * 4), 2) * 2 / std::pow(4 * pi, 3);
        const auto expected = std::polar(std::sqrt(power), 0.7 + 2 * pi * f[i] * echo.delayS);
        if (std::abs(1. - echo.values[i] / expected) > 1e-11) throw std::runtime_error("Bistatic echo failed");
    }
    Scene scene;
    scene.add(Rectangle{{1,0,0},Vec3::UnitY(),Vec3::UnitZ(),3,3},Material::pec());
    const auto compiled = compile_scene(scene);
    const auto blocked = radar_echo(tx, rx, target, f, &compiled);
    if (blocked.visible || blocked.values[0] != Complex{}) throw std::runtime_error("Blocked echo retained");

    for (std::size_t n : {5, 8, 15, 32}) {
        SamplingOptions options{{0., .5, 1., .5, 0.}, n, 2e-9, 10.001e9};
        const auto h = to_cir(f, echo.values, options);
        for (std::size_t j = 0; j < n; ++j) {
            Complex expected{};
            for (std::size_t i = 0; i < f.size(); ++i)
                expected += options.window[i] * echo.values[i] *
                            std::polar(.5, -2 * pi * (f[i] - *options.referenceHz) * h.delayS[j]);
            if (std::abs(h.samples[j] - expected) > 1e-16) throw std::runtime_error("Shifted CIR failed");
        }
    }
    try {
        to_cir({1., 2., 4.}, {1., 2., 3.});
        throw std::runtime_error("Accepted a nonuniform grid");
    } catch (const std::invalid_argument &) {}
    std::cout << "Bistatic radar and sampled response tests passed\n";
} catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
