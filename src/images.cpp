#include "images.hpp"
#include "queries.hpp"
#include "scene_data.hpp"
#include <algorithm>
#include <cmath>
#include <set>

namespace rt::detail {
    namespace {
        using Sequence = std::vector<std::size_t>;

        struct Image {
            Vec3 position; // receiver reflected through this suffix in reverse order
            Sequence sequence;
        };

        Vec3 reflect_point(const Vec3 &point, const Plane &plane) {
            return point - 2 * plane.normal.dot(point - plane.base) * plane.normal;
        }

        bool is_curved(const Surface &s) {
            return std::holds_alternative<Sphere>(s) || std::holds_alternative<Cylinder>(s);
        }

        struct Discovery {
            SimulationResult &result;
            const CompiledScene &compiled;
            const RefinementOptions &refinement;
            const Vec3 &tx = result.transmitter.position;
            const Vec3 &rx = result.receiver.position;
            const SolverConfig &config = result.config;
            SolverDiagnostics &stats = result.diagnostics;
            QueryScene scene{compiled.scene().surfaces(), &compiled};
            std::set<Sequence> attempted;
            int completeOrder = 0;

            void image(const Image &image) {
                const Vec3 offset = image.position - tx;
                const double length = offset.norm();
                if (length == 0 || length > config.maxDistance + refinement.receiverTolerance) return;
                auto exact = refinement;
                exact.maxIterations = 0;
                auto path = refine(tx, offset / length, rx, scene, image.sequence, exact);
                // The replay tests the actual finite faces, all occluders and
                // path order. Discard virtual images with no physical path.
                if (!image.sequence.empty() && path.status == RefinementStatus::InvalidGeometry) return;
                std::vector<Vec3> vertices{tx};
                for (const auto &hit : path.geometry.reflections) vertices.push_back(hit.position);
                vertices.push_back(rx);
                result.candidates.push_back({std::move(path), std::move(vertices)});
            }

            void enumerate() {
                image({rx, {}}); // an unobstructed direct path needs no sampled seed
                const auto &patches = compiled.planar_patches();
                const int limit = std::min(config.maxImageOrder, config.maxReflections);
                if (!limit || patches.empty()) return;
                std::vector<Plane> planes;
                planes.reserve(patches.size());
                for (auto id : patches) planes.push_back(*plane_of(scene.surfaces[id]));
                std::vector<Image> previous{{rx, {}}}, next;
                std::size_t remaining = config.imageBudget;
                // Breadth first so a small higher-order budget cannot starve
                // any one-bounce reflection. Never mirror twice consecutively
                // across one patch, even for a triangulated face.
                for (int order = 1; order <= limit && !previous.empty(); ++order) {
                    attempted.clear();
                    next.clear();
                    for (const auto &suffix : previous) {
                        for (std::size_t j = 0; j < patches.size(); ++j) {
                            const auto id = patches[j];
                            if (!suffix.sequence.empty() && suffix.sequence.front() == id) continue;
                            if (order > 1) {
                                if (!remaining) {
                                    stats.imageBudgetExhausted = true;
                                    result.warnings.emplace_back("Image search exhausted its higher-order budget");
                                    return;
                                }
                                --remaining;
                            }
                            stats.imageOrder = order;
                            ++stats.imageTrials;
                            const auto &plane = planes[j];
                            const double side = plane.normal.dot(suffix.position - plane.base);
                            // Distance to the infinite plane bounds every
                            // continuation of this suffix, independent of Tx.
                            if (side == 0 || std::abs(side) > config.maxDistance) continue;
                            Image candidate{reflect_point(suffix.position, plane), {id}};
                            candidate.sequence.insert(candidate.sequence.end(), suffix.sequence.begin(),
                                                      suffix.sequence.end());
                            if (order > 1) attempted.insert(candidate.sequence);
                            // The first reflection is reachable only if both
                            // physical legs stay on the same side of its plane.
                            if (plane.normal.dot(tx - plane.base) * side > 0) image(candidate);
                            if (order < limit && patches.size() > 1) next.push_back(std::move(candidate));
                        }
                    }
                    completeOrder = order;
                    previous.swap(next);
                }
                attempted.clear();
            }

            // A colocated source and receiver have known one-bounce normal
            // directions on spheres, cylinder walls and closed cylinder caps.
            // Newton still replays the whole scene and checks the finite extent.
            void normal_returns() {
                if ((tx - rx).squaredNorm() != 0) return;
                for (std::size_t id = 0; id < scene.surfaces.size(); ++id) {
                    const auto test = [&](const Vec3 &axis) {
                        if (axis.squaredNorm() == 0) return;
                        for (double sign : {-1., 1.}) {
                            auto path = refine(tx, sign * axis.normalized(), rx, scene, {id}, refinement);
                            if (path.status == RefinementStatus::Converged) {
                                const auto hit = path.geometry.reflections.front().position;
                                result.candidates.push_back({std::move(path), {tx, hit, rx}});
                            }
                        }
                    };
                    if (const auto *sphere = std::get_if<Sphere>(&scene.surfaces[id]))
                        test(sphere->center - tx);
                    if (const auto *cylinder = std::get_if<Cylinder>(&scene.surfaces[id])) {
                        const Vec3 q = cylinder->center - tx;
                        test(q - cylinder->axis * cylinder->axis.dot(q));
                        if (cylinder->capped) test(cylinder->axis);
                    }
                }
            }

            // A specular point on a convex sphere lies in the great-circle
            // plane through both ports. On a cylinder the same construction
            // works in cross section, then stationarity fixes the height.
            // Restrict the root to the arc visible from both exterior points.
            void exterior_returns() {
                if (tx == rx) return;
                for (std::size_t id = 0; id < scene.surfaces.size(); ++id) {
                    const auto &surface = scene.surfaces[id];
                    const auto *sphere = std::get_if<Sphere>(&surface);
                    const auto *cylinder = std::get_if<Cylinder>(&surface);
                    if (!sphere && !cylinder) continue;
                    const auto verify = [&](const Vec3 &point) {
                        const Vec3 direction = point - tx;
                        if (direction.squaredNorm() == 0) return;
                        auto path = refine(tx, direction.normalized(), rx, scene, {id}, refinement);
                        if (path.status == RefinementStatus::Converged)
                            result.candidates.push_back({std::move(path), {tx, point, rx}});
                    };
                    const Vec3 &center = sphere ? sphere->center : cylinder->center;
                    const double radius = sphere ? sphere->radius : cylinder->radius;
                    Vec3 a = tx - center, b = rx - center;
                    double za = 0, zb = 0;
                    if (cylinder) {
                        const Vec3 &axis = cylinder->axis;
                        za = axis.dot(a);
                        zb = axis.dot(b);
                        a -= za * axis;
                        b -= zb * axis;
                        if (cylinder->capped) {
                            for (double height : {-cylinder->halfLength, cylinder->halfLength}) {
                                if ((za-height)*(zb-height) <= 0) continue;
                                const double u = (height-za) / (2*height-za-zb);
                                const Vec3 p = (1-u)*a + u*b;
                                if (p.norm() < radius) verify(center + p + height*axis);
                            }
                        }
                    }
                    const double ra = a.norm(), rb = b.norm();
                    if (ra <= radius || rb <= radius || ra + rb - 2*radius > config.maxDistance) continue;
                    const Vec3 first = a / ra, last = b / rb;
                    const double gamma = std::atan2(first.cross(last).norm(), first.dot(last));
                    double low = std::max(0., gamma - std::acos(radius/rb));
                    double high = std::min(gamma, std::acos(radius/ra));
                    if (high < low) continue;
                    Vec3 normal = first;
                    if (gamma > 1e-14) {
                        const Vec3 tangent = first.cross(last).cross(first).normalized();
                        // The length derivative is monotone on the lit arc.
                        for (int i = 0; i < 50; ++i) {
                            const double theta = .5 * (low + high);
                            normal = std::cos(theta)*first + std::sin(theta)*tangent;
                            const Vec3 p = radius * normal;
                            if (ra * std::sin(theta) * (b-p).norm() < rb * std::sin(gamma-theta) * (a-p).norm())
                                low = theta;
                            else high = theta;
                        }
                    }
                    Vec3 point = center + radius * normal;
                    if (cylinder) {
                        const double da = (a-radius*normal).norm(), db = (b-radius*normal).norm();
                        const double height = (za*db + zb*da)/(da+db);
                        if (std::abs(height) >= cylinder->halfLength) continue;
                        point += height * cylinder->axis;
                    }
                    verify(point);
                }
            }

            void sample() {
                if (!config.maxReflections) return;
                if (!compiled.has_curved_surfaces() && (compiled.planar_patches().size() < 2 ||
                    completeOrder >= config.maxReflections)) return;
                normal_returns();
                exterior_returns();
                const TraceOptions options{config.maxReflections, config.maxDistance, refinement.tMin};
                auto directions = launch_directions(config.rayCount);
                if ((rx - tx).squaredNorm() > 0) directions.push_back((rx - tx).normalized());
                for (const auto &direction : directions) {
                    ++stats.launchedRays;
                    TracedRay ray(tx, direction);
                    bool received = false;
                    const auto traced = trace(ray, scene, rx, config.receptionRadius, options,
                        [&](const TracedRay &candidate, double distance) {
                            received = true;
                            ++stats.receptions;
                            if (candidate.reflections.empty()) return;
                            Sequence sequence;
                            bool planar = true;
                            for (const auto &hit : candidate.reflections) {
                                sequence.push_back(scene.patch(hit.surfaceIndex));
                                planar &= !is_curved(scene.surfaces[hit.surfaceIndex]);
                            }
                            if (planar) {
                                if (sequence.size() <= static_cast<std::size_t>(completeOrder) ||
                                    !attempted.insert(sequence).second) return;
                                Vec3 virtualRx = rx;
                                for (auto it = sequence.rbegin(); it != sequence.rend(); ++it)
                                    virtualRx = reflect_point(virtualRx, *plane_of(scene.surfaces[*it]));
                                image({virtualRx, std::move(sequence)});
                                return;
                            }
                            auto path = refine(tx, direction, rx, scene, sequence, refinement);
                            auto &vertices = result.candidates.emplace_back(std::move(path), candidate.vertices)
                                                 .coarseVertices;
                            if (distance > 0) vertices.push_back(candidate.position() + distance * candidate.direction);
                        });
                    const auto status = received ? TraceStatus::Received : traced.status;
                    ++result.traceStatusCounts[static_cast<std::size_t>(status)];
                }
            }
        };
    } // namespace

    void discover(SimulationResult &result, const CompiledScene &scene, const RefinementOptions &refinement) {
        Discovery search{result, scene, refinement};
        search.enumerate();
        search.sample();
    }
} // namespace rt::detail
