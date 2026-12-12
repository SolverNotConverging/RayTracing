#include <raytracing/solver.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>

using namespace rt;

namespace {
    const Vec3 O = Vec3::Zero(), X = Vec3::UnitX(), Y = Vec3::UnitY(), Z = Vec3::UnitZ();
    const auto pec = Material::pec();

    void check(bool pass, const char *message) {
        if (!pass) throw std::runtime_error(message);
    }

    void wall_coverage() {
        SolverConfig c;
        c.maxReflections = 1;
        c.receptionRadius = 1e-7;
        for (int i = 0; i < 18; ++i) {
            const double r = 1 + i * 0.5, delay = 2 * r / speedOfLight;
            const Complex reference = -std::polar(1 / (2 * r), 2 * pi * c.frequencyHz * delay);
            for (int angle = 0; angle < 360; ++angle) {
                const double a = angle * pi / 180;
                const Vec3 normal(std::cos(a), std::sin(a), 0);
                Scene wall;
                wall.add(Rectangle{r * normal, Z.cross(normal), Z, 3, 3}, pec);
                const auto compiled = compile_scene(wall);
                for (auto count : {2000, 8000, 20000}) {
                    c.rayCount = count;
                    const auto result = solve_compiled(compiled, {O}, {O}, c);
                    check(result.diagnostics.launchedRays == 0 && result.diagnostics.imageTrials == 1,
                          "A planar one-bounce search sampled directions");
                    const auto &taps = result.impulseResponse.taps;
                    check(taps.size() == 1 && std::abs(taps[0].delay - delay) < 1e-13 &&
                          std::abs(taps[0].coefficient - reference) < 1e-6 * std::abs(reference),
                          "Incorrect PEC wall complex return or delay");
                }
            }
        }
    }

    void curved_one_bounce() {
        SolverConfig cfg;
        cfg.maxReflections = 1;
        cfg.rayCount = 1;
        cfg.receptionRadius = 1e-8;
        const auto check_surface = [&](Surface surface, const Vec3 &point, const Vec3 &normal, Vec3 tangent) {
            Scene scene;
            scene.add(surface, pec);
            const Vec3 a = point + 2 * normal + tangent, b = point + 3 * normal - 1.5 * tangent;
            for (bool reverse : {false, true}) {
                auto paths = solve(scene, {reverse ? b : a}, {reverse ? a : b}, cfg).paths;
                check(paths.size() == 2, "Expected direct and exterior reflection");
                const auto &bounce = paths[0].vertices().size() == 3 ? paths[0] : paths[1];
                check(bounce.field && (bounce.vertices()[1]-point).norm() < 1e-10,
                      "Incorrect exterior stationary point");
            }
        };
        check_surface(Sphere{O,1}, X, X, Y + .3*Z);
        check_surface(Cylinder{O,Z,1,2,false}, X + .4*Z, X, Y + .6*Z);
        check_surface(Cylinder{O,Z,1,2,true}, 2*Z, Z, X);
    }

    void seams() {
        const Vec3 a(1,-3,-3), b(1,3,-3), c(1,3,3), d(1,-3,3);
        for (bool reverse : {false, true}) {
            Scene scene;
            scene.add(reverse ? Triangle{a,d,c} : Triangle{a,b,c}, pec);
            scene.add(reverse ? Triangle{c,b,a} : Triangle{a,d,c}, Material::pec("metal"));
            const auto compiled = compile_scene(scene);
            check(compiled.planar_patches().size() == 1 && !compiled.on_boundary(0, X) &&
                  compiled.on_boundary(0, a), "Interior diagonal or exterior corner misclassified");
            const auto r = solve_compiled(compiled, {O}, {O});
            check(r.paths.size() == 1 && r.diagnostics.fieldCount == 1 &&
                  std::abs(std::abs(r.paths[0].coefficient) - 0.5) < 1e-12, "Lost or duplicated seam return");
        }
        Scene tee;
        tee.add(Rectangle{X - Y, Y, Z, 1, 2}, pec);
        tee.add(Rectangle{X + Y + Z, Y, Z, 1, 1}, pec);
        check(compile_scene(tee).on_boundary(0, X), "Real reentrant corner disappeared");
        tee.add(Rectangle{X + Y - Z, -Y, Z, 1, 1}, pec);
        check(!compile_scene(tee).on_boundary(0, X), "Artificial T-junction became an edge");
        Scene edge;
        edge.add(Rectangle{X + Y, Y, Z, 1, 1}, pec);
        const auto hit = solve(edge, {O}, {O});
        check(hit.paths.empty() && hit.candidates.size() == 1 &&
              hit.candidates[0].refinement.status == RefinementStatus::UnresolvedEdge,
              "An aperture edge received a full specular return");
        edge.add(Rectangle{X - Y, Y, Z, 1, 1}, Material::dielectric(4));
        const auto junction = compile_scene(edge);
        check(junction.planar_patches().size() == 2 && junction.closest_hit(O, X)->ambiguous,
              "Material junction was merged");
        edge.add(Rectangle{X, Y, Z, 1, 1}, pec);
        bool rejected = false;
        try { compile_scene(edge); } catch (const std::invalid_argument &) { rejected = true; }
        check(rejected, "Conflicting sheet overlap was silently resolved");
    }

    void images() {
        SolverConfig config;
        config.rayCount = 1;
        config.maxReflections = config.maxImageOrder = 3;
        Scene corridor;
        corridor.add(Rectangle{X, Y, Z, 4, 4}, pec);
        corridor.add(Rectangle{-X, Y, Z, 4, 4}, pec);
        const auto a = solve(corridor, {O}, {O}, config);
        check(a.paths.size() == 6 && a.impulseResponse.taps.size() == 3 &&
              a.diagnostics.imageOrder == 3 && a.diagnostics.imageTrials == 6, "Missing corridor images");
        for (int i = 0; i < 3; ++i) {
            const auto &tap = a.impulseResponse.taps[i];
            check(tap.paths.size() == 2 && std::abs(tap.delay * speedOfLight - 2 * (i + 1)) < 1e-12,
                  "Equal-delay paths were deduplicated or misgrouped");
        }
        config.imageBudget = 1;
        const auto b = solve(corridor, {O}, {O}, config);
        check(b.diagnostics.imageBudgetExhausted && b.diagnostics.imageTrials == 3 &&
              b.diagnostics.launchedRays == 1, "Budget did not trigger sampled fallback");
        Scene wall;
        wall.add(Rectangle{2*X, Y, Z, 3, 1}, pec);
        const auto snapshot = compile_scene(wall);
        const Vec3 rx = X + 0.5 * Y;
        const auto f = solve_compiled(snapshot, {O}, {rx}, config);
        const auto r = solve_compiled(snapshot, {rx}, {O}, config);
        check(f.paths.size() == 2 && r.paths.size() == 2 &&
              std::abs(frequency_response(f.impulseResponse) - frequency_response(r.impulseResponse)) < 1e-10,
              "Endpoint exchange changed the two-ray solution");
        wall.add(Sphere{Vec3(1, 1./6, 0), 0.05}, pec);
        config.maxReflections = 1;
        const auto shielded = solve(wall, {O}, {rx}, config);
        // The sphere blocks the wall image and contributes its own bistatic echo.
        bool direct = false, sphereEcho = false;
        for (const auto &path : shielded.paths) {
            const auto &hits = path.refinement.geometry.reflections;
            direct |= hits.empty();
            sphereEcho |= hits.size() == 1 && hits[0].surfaceIndex == 1;
        }
        check(shielded.paths.size() == 2 && direct && sphereEcho &&
              solve_compiled(snapshot, {O}, {rx}, config).paths.size() == 2,
              "Curved blocker ignored or compiled snapshot changed after editing the scene");
        Scene thin;
        thin.add(Rectangle{1e-5 * X, Y, Z, 1, 1}, pec);
        config.refinement.tMin = 1e-4;
        config.maxReflections = 0;
        check(solve(thin, {O}, {X}, config).paths.empty(),
              "Self-hit suppression leaked through a wall near the transmitter");
        // The two paths to the mirror at (1,1,0) are separated by 20 um at
        // this blocker. Only the outgoing leg hits it within tMin of the mirror.
        Scene shield;
        shield.add(Rectangle{X, Y, Z, 2, 2}, pec);
        shield.add(Rectangle{{1-1e-5,1+1e-5,0},Y,Z,4e-6,1}, pec);
        config.maxReflections = 1;
        check(solve(shield, {O}, {2*Y}, config).paths.size() == 1,
              "Self-hit suppression hid a blocker on the last leg");
    }

    void variational_spreading() {
        SolverConfig config;
        config.rayCount = 1; // the Fibonacci launch points exactly along +x
        config.maxReflections = 1;
        const auto compare = [&](const Scene &scene, const Vec3 &tx, const Vec3 &rx,
                                 const std::vector<std::size_t> &sequence) {
            const auto result = solve(scene, {tx}, {rx}, config);
            for (const auto &path : result.paths) {
                std::vector<std::size_t> ids;
                for (const auto &hit : path.refinement.geometry.reflections) ids.push_back(hit.surfaceIndex);
                if (ids != sequence) continue;
                const auto &actual = path.spreading;
                const auto reference = calculate_spreading(tx, path.refinement.launchDirection,
                                                          rx, scene.surfaces(), ids);
                check(actual.status == SpreadingStatus::Valid && reference.status == SpreadingStatus::Valid &&
                      actual.angularStep == 0 && reference.angularStep > 0 &&
                      actual.causticCount == reference.causticCount &&
                      (actual.jacobian - reference.jacobian).norm() < 1e-6 * reference.jacobian.norm() &&
                      std::abs(*actual.fieldFactor / *reference.fieldFactor - 1) < 1e-6,
                      "Variational spreading differs from independent finite differences");
                return;
            }
            throw std::runtime_error("Exact curved seed failed to reach receiver");
        };
        for (double angle : {0.0, 0.2, 0.6}) {
            const Vec3 normal{std::cos(angle), std::sin(angle), 0};
            const Vec3 rx = 1.5 * reflected_direction(X, normal);
            for (const auto &shape : std::vector<Surface>{Sphere{normal,1}, Cylinder{normal,Z,1,2}}) {
                Scene scene;
                scene.add(shape, pec);
                compare(scene, -2*X, rx, {0});
            }
        }
        config.maxReflections = 2;
        Scene mixed;
        mixed.add(Rectangle{X,Y,Z,2,2}, pec);
        mixed.add(Sphere{-2*X,0.5}, pec);
        compare(mixed, O, O, {0,1});
    }

    void queries() {
        Scene scene;
        for (int i = 0; i < 24; ++i) {
            scene.add(Sphere{{double(i)-12,2,0},0.4}, pec);
            scene.add(Cylinder{{double(i)-12,-2,0},Z,0.3,1,true}, pec);
        }
        scene.add(Rectangle{X,Y,Z,1,1},pec);
        scene.add(Rectangle{Y,X,Z,1,1},pec);
        const auto indexed = compile_scene(scene), raw = compile_scene(scene, false);
        auto compare = [&](const Vec3 &o, const Vec3 &d, double limit) {
            const auto a = indexed.closest_hit(o,d,1e-8,limit), b = raw.closest_hit(o,d,1e-8,limit);
            check(bool(a) == bool(b) && indexed.occluded(o,d,1e-8,limit) == bool(b),
                  "BVH visibility differs from reference");
            if (a) check(a->distance == b->distance && a->surfaceIndex == b->surfaceIndex &&
                         a->ambiguous == b->ambiguous && a->coincidentSurfaces == b->coincidentSurfaces,
                         "BVH hit identity or ties differ from reference");
        };
        compare(O,(X+Y).normalized(),infinity);
        compare(O,X,1.);
        compare(O,X,1.-1e-10);
        std::mt19937 rng(314159);
        std::uniform_real_distribution<double> s(-1,1);
        for (int i = 0; i < 2000; ++i)
            compare({11*s(rng),3*s(rng),s(rng)},Vec3(s(rng),s(rng),s(rng)).normalized(),5.);
    }
}

int main() try {
    wall_coverage();
    curved_one_bounce();
    seams();
    images();
    variational_spreading();
    queries();
    std::cout << "19,440 wall echoes, physical patches, image paths and BVH checks passed\n";
    return 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
