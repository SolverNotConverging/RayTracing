#include <raytracing/layers.hpp>
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace rt::layers {
    namespace {
        void require(bool ok, const char *why) {
            if (!ok) throw std::invalid_argument(why);
        }

        double background_index(const Material &medium, double f) {
            const auto n = medium.index(f);
            require(n.imag() == 0, "Layer stack requires a lossless exterior dielectric");
            return n.real();
        }

        // Scale each characteristic matrix by exp(+i k0 q d) before multiplying.
        // This avoids growing exponentials even for strongly attenuating or
        // evanescent waves. For TM the continuous tangential variable is H.
        std::pair<Complex, Complex> plane_response(const Stack &stack, double f, double cosine, bool tm) {
            const auto &outside = stack.background();
            const double n = background_index(outside, f);
            const double tangent2 = n * n * (1 - cosine * cosine);
            const auto parameter = [&](const Material &m) -> Complex {
                return tm ? m.permittivity(f) : Complex(m.mu);
            };
            const Complex y0 = n * cosine / parameter(outside);
            Complex a = 1, b = y0, scale = 1;
            for (auto it = stack.layers().rbegin(); it != stack.layers().rend(); ++it) {
                const Complex q = normal_wavenumber(it->material, tangent2, f);
                const Complex y = q / parameter(it->material);
                const double kd = wavenumber(f) * it->thickness;
                const Complex phase = std::exp(Complex(0, kd) * q);
                const Complex c = (1.0 + phase * phase) / 2.0;
                // lim[-i exp(i x) sin(x)/q] at q=0, with x=k0 d q.
                const Complex sineOverY = std::abs(kd * q) < 1e-7
                    ? Complex(0, -kd) * parameter(it->material) * phase
                    : (1.0 - phase * phase) / (2.0 * y);
                const Complex nextA = c * a + sineOverY * b;
                const Complex nextB = y * y * sineOverY * a + c * b;
                const double norm = std::max(std::abs(nextA), std::abs(nextB));
                require(norm > 0 && std::isfinite(norm), "Singular layer matrix");
                a = nextA / norm;
                b = nextB / norm;
                scale *= phase / norm;
            }
            const Complex denominator = y0 * a + b;
            return {(y0 * a - b) / denominator, 2.0 * y0 * scale / denominator};
        }

        struct Region {
            const Material *material;
            double depth;
            Complex indexSquared;
            int original;
        };

        Complex normal_component(Complex square, double tangent) {
            return std::sqrt(square - tangent * tangent);
        }

        // Solve Snell's invariant b = n sin(theta) by enforcing the lateral
        // displacement between the endpoints for this particular echo.
        std::optional<Path> trace(const Rectangle &front, const Vec3 &normal, const Vec3 &tx, const Vec3 &rx,
                                  const std::vector<Region> &regions, const std::vector<int> &visits,
                                  int reflections, double f) {
            const Vec3 delta = rx - tx;
            const Vec3 lateral = delta - normal.dot(delta) * normal;
            const double rho = lateral.norm();
            const Vec3 tangentAxis = rho > 1e-14 * delta.norm() ? lateral.normalized() : front.v;
            const auto offset = [&](double b) {
                double result = 0;
                for (const int id: visits) {
                    const auto &region = regions[id];
                    result += region.depth * b / normal_component(region.indexSquared, b).real();
                }
                return result;
            };
            double b = 0;
            if (rho > 0) {
                double lo = 0, hi = infinity;
                for (const auto &region: regions) hi = std::min(hi, std::sqrt(region.indexSquared.real()));
                hi = std::nextafter(hi, 0.0);
                require(offset(hi) >= rho, "Near-critical weak-loss ray unsupported; use a wave model");
                for (int i = 0; i < 64; ++i) {
                    const double mid = (lo + hi) / 2;
                    if (offset(mid) < rho) lo = mid;
                    else hi = mid;
                }
                b = (lo + hi) / 2;
                require(std::abs(offset(b) - rho) <= 1e-10 * delta.norm(),
                        "Near-grazing layer path failed the endpoint tolerance");
            }

            std::vector<Complex> q;
            for (const auto &region: regions) q.push_back(normal_component(region.indexSquared, b));
            Path path;
            path.internalReflections = reflections;
            path.direction = (q.front().real() * normal + b * tangentAxis).normalized();
            path.sAxis = normal.cross(tangentAxis).normalized();
            path.vertices.push_back(tx);
            path.s = path.p = 1.0;
            double radialDerivative = 0, azimuthScale = 0;
            Vec3 point = tx;
            int sign = 1;
            Complex optical = b * rho;
            for (std::size_t i = 0; i < visits.size(); ++i) {
                const int id = visits[i];
                const auto &region = regions[id];
                const double depth = region.depth;
                path.regions.push_back(region.original);
                optical += q[id] * depth;
                azimuthScale += depth / q[id].real();
                radialDerivative += depth * (1 + b * b / std::norm(q[id])) / q[id].real();
                if (i + 1 == visits.size()) break;

                point += depth * (sign * normal + (b / q[id].real()) * tangentAxis);
                const Vec3 local = point - front.center;
                if (std::abs(local.dot(front.u)) > front.halfWidth ||
                    std::abs(local.dot(front.v)) > front.halfHeight) return std::nullopt;
                path.vertices.push_back(point);

                const int next = visits[i + 1];
                const int across = id + sign;
                const auto coeff = fresnel_normal(*region.material, *regions[across].material, q[id], q[across], f);
                if (id == next) {
                    path.s *= coeff.rs;
                    path.p *= coeff.rp;
                    sign = -sign;
                } else {
                    path.s *= coeff.ts;
                    path.p *= coeff.tp;
                }
            }
            path.vertices.push_back(rx);
            // dA/dOmega = (n0 cos(theta0))^2 (rho/b) d(rho)/db, with
            // rho/b evaluated analytically at b=0. Recovers R^2 in free space.
            path.spreading = 1.0 / (q.front().real() * std::sqrt(azimuthScale * radialDerivative));
            path.opticalPath = optical.real();
            path.delay = optical.real() / speedOfLight;
            const Complex propagation = std::polar(path.spreading * std::exp(-wavenumber(f) * optical.imag()),
                                                   2 * pi * std::remainder(f * path.delay, 1.0));
            path.s *= propagation;
            path.p *= propagation;
            return path;
        }
    } // namespace

    Stack::Stack(Rectangle front, std::vector<Layer> layers, Material background)
        : front_(std::move(front)), layers_(std::move(layers)), background_(std::move(background)) {
        validate_surface(front_);
        background_.validate();
        require(background_.kind == MaterialKind::Dielectric, "Exterior must be a dielectric");
        require(!layers_.empty(), "A stack needs at least one layer");
        for (const auto &layer: layers_) {
            layer.material.validate();
            require(layer.material.kind == MaterialKind::Dielectric && layer.thickness > 0,
                    "Each layer needs a dielectric and a positive thickness");
            thickness_ += layer.thickness;
        }
        require(std::isfinite(thickness_), "Layer thickness must be finite");
    }

    Fresnel Stack::plane_wave(double cosine, double f) const {
        require(cosine > 0 && cosine <= 1, "Expected an incidence cosine in (0,1]");
        const auto [rs, ts] = plane_response(*this, f, cosine, false);
        const auto [rp, tp] = plane_response(*this, f, cosine, true);
        return {rs, rp, ts, tp};
    }

    Vec3C Path::field(const Vec3C &sourceFarfield) const {
        const Vec3C te = sAxis.cast<Complex>(), tm = sAxis.cross(direction).cast<Complex>();
        return s * te.dot(sourceFarfield) * te + p * tm.dot(sourceFarfield) * tm;
    }

    std::vector<Path> Stack::paths(const Vec3 &tx, const Vec3 &rx, double f, int maxReflections) const {
        require(tx.allFinite() && rx.allFinite() && maxReflections >= 0, "Invalid layer endpoints or reflection count");
        Vec3 normal = front_.u.cross(front_.v);
        double dTx = normal.dot(tx - front_.center), dRx = normal.dot(rx - front_.center);
        const bool reverse = dTx > thickness_ && dRx < 0;
        if (reverse) {
            normal = -normal;
            dTx = thickness_ - dTx;
            dRx = thickness_ - dRx;
        }
        require(dTx < 0 && dRx > thickness_, "Layer paths require endpoints outside opposite faces");
        const double n0 = background_index(background_, f);
        std::vector<Region> regions{{&background_, -dTx, n0 * n0, -1}};
        for (std::size_t i = 0; i < layers_.size(); ++i) {
            const auto j = reverse ? layers_.size() - 1 - i : i;
            const auto &layer = layers_[j];
            const auto &m = layer.material;
            const Complex n = m.index(f);
            require(n.imag() <= 0.01 * n.real(), "Point-layer ray model requires weak loss; use plane_wave for high loss");
            regions.push_back({&m, layer.thickness, m.permittivity(f) * m.mu, static_cast<int>(j)});
        }
        regions.push_back({&background_, dRx - thickness_, n0 * n0, -1});
        std::vector<Path> result;
        const int last = static_cast<int>(regions.size() - 1);
        // Explicit stack avoids recursion for many layers and long echo trains.
        struct Frame { int id, sign, reflections, step; };
        std::vector<Frame> stack{{1, 1, 0, 0}};
        std::vector<int> visits{0};
        std::size_t trials = 0;
        while (!stack.empty()) {
            auto &v = stack.back();
            const int next = v.id + v.sign;
            if (v.step == 0) {
                if (++trials > 1000000)
                    throw std::length_error("Too many layer paths; reduce max_internal_reflections");
                visits.push_back(v.id);
                v.step = 1;
                if (v.id == last) {
                    if (auto path = trace(front_, normal, tx, rx, regions, visits, v.reflections, f))
                        result.push_back(std::move(*path));
                } else if (next > 0) stack.push_back({next, v.sign, v.reflections, 0});
            } else if (v.step == 1 && v.id != last && v.reflections < maxReflections &&
                       !regions[v.id].material->equivalent(*regions[next].material)) {
                v.step = 2;
                stack.push_back({v.id, -v.sign, v.reflections + 1, 0});
            } else {
                visits.pop_back();
                stack.pop_back();
            }
        }
        std::stable_sort(result.begin(), result.end(), [](const Path &a, const Path &b) { return a.delay < b.delay; });
        return result;
    }

    Response Stack::frequency_response(const Transmitter &tx, const Receiver &rx,
                                       const std::vector<double> &frequencies,
                                       int maxReflections, bool matchedPort) const {
        require(!frequencies.empty(), "Expected at least one frequency");
        Response result;
        const auto nf = frequencies.size();
        result.values.reserve(nf);
        std::map<std::vector<int>, std::size_t> pathIds;
        for (std::size_t i = 0; i < nf; ++i) {
            const double f = frequencies[i];
            tx.antenna.validate(f, background_);
            rx.antenna.validate(f, background_);
            rx.antenna.reference_power(f, background_);
            double gain = 1;
            if (matchedPort) {
                const double lambda = speedOfLight / (f * background_index(background_, f));
                const double power = tx.antenna.reference_power(f, background_);
                gain = lambda / (4 * pi) * std::sqrt(2 * pi / (background_.impedance(f).real() * power));
            }
            auto arrivals = paths(tx.position, rx.position, f, maxReflections);
            if (i == 0) {
                for (std::size_t j = 0; j < arrivals.size(); ++j) pathIds.emplace(arrivals[j].regions, j);
                if (arrivals.size() > result.fields.max_size() / 3 / nf)
                    throw std::length_error("Layer response is too large");
                result.contributions.resize(arrivals.size() * nf);
                result.fields.resize(3 * arrivals.size() * nf);
            }
            if (arrivals.size() != pathIds.size()) result.aligned = false;
            Complex sum = 0, error = 0;
            for (const auto &path: arrivals) {
                const Vec3C incident = tx.antenna.farfield(path.direction, f, background_);
                const Vec3C field = path.field(incident);
                const Complex value = gain * rx.antenna.receive(-path.direction, field, f, background_);
                const Complex corrected = value - error, next = sum + corrected;
                error = (next - sum) - corrected;
                sum = next;
                if (!result.aligned) continue;
                const auto found = pathIds.find(path.regions);
                if (found == pathIds.end()) {
                    result.aligned = false;
                    continue;
                }
                const auto index = found->second * nf + i;
                result.contributions[index] = value;
                for (int k = 0; k < 3; ++k) result.fields[3 * index + k] = field[k];
            }
            if (i == 0) result.paths = std::move(arrivals);
            result.values.push_back(sum);
        }
        if (!result.aligned) {
            result.paths.clear();
            result.contributions.clear();
            result.fields.clear();
        }
        return result;
    }
} // namespace rt::layers
