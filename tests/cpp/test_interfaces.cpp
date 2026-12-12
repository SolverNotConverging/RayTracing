#include <raytracing/beam.hpp>
#include <raytracing/layers.hpp>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace rt;

namespace {
    constexpr double f = 10e9;
    void near(Complex got, Complex expected, double tolerance, const char *message) {
        if (!(std::abs(got - expected) <= tolerance)) throw std::runtime_error(message);
    }

    void oblique_slab(Complex eps, bool tm) {
        // Compare the entire transmitted vector with an independent scalar
        // Fabry-Perot sum for the selected polarization in air.
        const double c = std::sqrt(0.75), k = wavenumber(f), d = 0.02;
        const Complex q = std::sqrt(eps - 0.25);
        const Complex y = tm ? q / eps : q;
        const Complex r = (y - c) / (y + c), p = std::exp(Complex(0, k * d) * q);
        const Complex t = (1.0 - r * r) * p / (1.0 - r * r * p * p);
        const Vec3 probe(0.57, 0, 1);
        const Vec3C polarization = tm ? Vec3C(c, 0, -0.5) : Vec3C(0, 1, 0);
        const auto glass = Material::dielectric(eps);
        beam::Scene scene;
        scene.add_volume(Box{{0, 0, .5}, {2, 2, d / 2}}, glass);
        beam::PlaneWave wave;
        wave.direction = {0.5, 0, c};
        wave.polarization = polarization;
        beam::SolverConfig cfg;
        cfg.frequencyHz = f;
        cfg.minPowerFraction = 0;
        cfg.maxDistance = 3;
        cfg.maxInteractions = 36;
        const auto result = beam::solve(scene, beam::Source{wave}, cfg);
        const Vec3C expected = polarization * t * std::polar(1.0, k * (0.5 * probe.x() + c * (probe.z() - d)));
        near((result.field_at(probe) - expected).norm(), 0, 2e-12, "Complex oblique slab field");
        const layers::Stack stack({{0, 0, .49}, Vec3::UnitX(), Vec3::UnitY(), 2, 2}, {{d, glass}});
        const auto coeff = stack.plane_wave(c, f);
        near(tm ? coeff.tp : coeff.ts, t, 1e-12, "Layer matrix disagrees with independent series");
    }
}

int main() try {
    const auto magnetic = Material::dielectric(1, 0, 4);
    const auto normal = fresnel({}, magnetic, 1, f);
    near(normal.ts, 4.0 / 3, 1e-12, "Magnetic TE transmission");
    near(normal.tp, 4.0 / 3, 1e-12, "Magnetic TM transmission");
    for (const Complex eps: {Complex(4), Complex(4, 1e-10), Complex(4, 0.02)})
        for (const bool tm: {false, true}) oblique_slab(eps, tm);

    const auto glass = Material::dielectric(4);
    const double cosine = std::cos(pi / 12);
    const auto lowLoss = fresnel(Material::dielectric({4, 1e-10}), {}, cosine, f);
    const auto clear = fresnel(glass, {}, cosine, f);
    near(lowLoss.rs, clear.rs, 1e-9, "TE loss limit");
    near(lowLoss.rp, clear.rp, 1e-9, "TM loss limit");

    const Rectangle front{{0, 0, .4}, Vec3::UnitX(), Vec3::UnitY(), 1, 1};
    const layers::Stack stack(front, {{.1, glass}});
    const auto echoes = stack.paths(Vec3::Zero(), Vec3::UnitZ(), f, 4);
    if (echoes.size() != 3) throw std::runtime_error("Slab internal path count");
    for (std::size_t i = 0; i < echoes.size(); ++i) {
        near(echoes[i].opticalPath, 1.1 + 0.4 * i, 1e-12, "Slab round trip");
        near(echoes[i].spreading, 1 / (0.95 + 0.1 * i), 1e-12, "Slab beam divergence");
    }
    const double width = 75 * speedOfLight / f;
    Antenna aperture = RectangularAperture{width, width};
    const auto power = aperture.reference_power(f);
    near(power * (2 * freeSpaceImpedance) / (width * width), 0.997825902, 1e-7, "75 wavelength aperture");
    std::get<RectangularAperture>(aperture.model).fieldX = 2;
    near(aperture.reference_power(f), 4 * power, 1e-12, "Changed excitation reused stale power");

    beam::SolverConfig config;
    config.frequencyHz = f;
    const auto simulated = beam::solve(beam::Scene{}, beam::Source{beam::GaussianBeam{}}, config);
    const Rectangle receive{{0, 0, 0}, Vec3::UnitX(), Vec3::UnitY(), .3, .2};
    const double peak = std::sqrt(4 * freeSpaceImpedance / (pi * .01));
    const double average = peak * pi * std::erf(3.) * std::erf(2.) / 24;
    near(simulated.aperture_response(receive, Vec3C::UnitX(), 32, 2), average, 1e-10, "Aperture mode");
    const std::vector<Vec3> points{{0, 0, 1}, {0, 0, 2}, {.03, .01, 1}};
    const auto serial = simulated.fields_at(points, 1), parallel = simulated.fields_at(points, 2);
    for (std::size_t i = 0; i < points.size(); ++i)
        near((serial[i] - parallel[i]).norm(), 0, 0, "Beam sample threading changed field");
    std::cout << "Oblique interfaces, weak loss, aperture power and transmitted layer paths passed\n";
    return 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
