#include "scene_data.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <type_traits>

namespace rt {
    namespace {
        using namespace detail;

        Bounds bounds(const Surface &surface) {
            Bounds box = std::visit([](const auto &s) -> Bounds {
                using T = std::decay_t<decltype(s)>;
                if constexpr (std::is_same_v<T, Triangle>) {
                    const Vec3 margin = Vec3::Constant(1e-10 * ((s.b - s.a).norm() + (s.c - s.a).norm()));
                    return {s.a.cwiseMin(s.b).cwiseMin(s.c) - margin,
                            s.a.cwiseMax(s.b).cwiseMax(s.c) + margin};
                } else {
                    Vec3 half;
                    if constexpr (std::is_same_v<T, Rectangle>)
                        half = s.halfWidth * s.u.cwiseAbs() + s.halfHeight * s.v.cwiseAbs();
                    else if constexpr (std::is_same_v<T, Cylinder>)
                        half = s.halfLength * s.axis.cwiseAbs() + Vec3::Constant(s.radius);
                    else
                        half = Vec3::Constant(s.radius);
                    return {s.center - half, s.center + half};
                }
            }, surface);
            // Enclose accepted finite-face tolerances and rounding at large offsets.
            const Vec3 magnitude = box.low.cwiseAbs().cwiseMax(box.high.cwiseAbs());
            const Vec3 margin = Vec3::Constant(simultaneousHitTolerance) +
                                32 * std::numeric_limits<double>::epsilon() * magnitude;
            box.low -= margin;
            box.high += margin;
            return box;
        }

        std::size_t build(SceneData &data, std::size_t first, std::size_t end) {
            const auto index = data.nodes.size();
            Node node{{}, first, end};
            for (auto j = first; j < end; ++j) {
                const auto &box = data.boxes[data.order[j]];
                node.box.low = node.box.low.cwiseMin(box.low);
                node.box.high = node.box.high.cwiseMax(box.high);
            }
            data.nodes.push_back(node);
            if (end - first > 4) {
                Eigen::Index axis;
                (node.box.high - node.box.low).maxCoeff(&axis);
                const auto middle = first + (end - first) / 2;
                const auto center = [&](std::size_t id) {
                    const auto &box = data.boxes[id];
                    return box.low[axis] + box.high[axis];
                };
                auto begin = data.order.begin();
                std::nth_element(begin + first, begin + middle, begin + end, [&](auto a, auto b) {
                    return center(a) == center(b) ? a < b : center(a) < center(b);
                });
                const auto left = build(data, first, middle);
                const auto right = build(data, middle, end);
                data.nodes[index].left = left;
                data.nodes[index].right = right;
            }
            return index;
        }

        double entry(const Bounds &box, const Vec3 &origin, const Vec3 &dir, double t0, double t1) {
            for (int axis = 0; axis < 3; ++axis) {
                if (dir[axis] == 0) {
                    if (origin[axis] < box.low[axis] || origin[axis] > box.high[axis]) return infinity;
                    continue;
                }
                double a = (box.low[axis] - origin[axis]) / dir[axis];
                double b = (box.high[axis] - origin[axis]) / dir[axis];
                if (a > b) std::swap(a, b);
                t0 = std::max(t0, a);
                t1 = std::min(t1, b);
                if (t0 > t1) return infinity;
            }
            return t0;
        }

        struct Query {
            const SceneData &data;
            const Vec3 &origin, &direction;
            double low, high;
            bool any;
            double best = infinity;
            std::vector<SurfaceHit> hits;

            double limit() const { return std::min(high, best + simultaneousHitTolerance); }

            bool visit(std::size_t index) {
                const auto &node = data.nodes[index];
                if (!node.left) {
                    for (auto j = node.first; j < node.end; ++j) {
                        const auto id = data.order[j];
                        const auto hit = intersect(origin, direction, data.scene.surfaces()[id], low, limit());
                        if (!hit) continue;
                        if (any) return true;
                        if (best - hit->distance > simultaneousHitTolerance) hits.clear();
                        best = std::min(best, hit->distance);
                        hits.push_back({hit->distance, hit->normal, id});
                    }
                    return false;
                }
                auto first = node.left, second = node.right;
                double a = entry(data.nodes[first].box, origin, direction, low, limit());
                double b = entry(data.nodes[second].box, origin, direction, low, limit());
                if (a > b) {
                    std::swap(first, second);
                    std::swap(a, b);
                }
                if (a != infinity && visit(first)) return true;
                return b != infinity && b <= limit() && visit(second);
            }

            std::optional<SurfaceHit> nearest() {
                if (data.nodes.empty()) return std::nullopt;
                visit(0);
                if (hits.empty()) return std::nullopt;
                std::erase_if(hits, [&](const auto &h) { return h.distance - best > simultaneousHitTolerance; });
                std::sort(hits.begin(), hits.end(),
                          [](const auto &a, const auto &b) { return a.surfaceIndex < b.surfaceIndex; });
                auto result = *std::find_if(hits.begin(), hits.end(), [&](const auto &h) {
                    return h.distance == best;
                });
                for (auto i = hits.begin(); i != hits.end(); ++i) {
                    result.coincidentSurfaces.push_back(i->surfaceIndex);
                    for (auto j = hits.begin(); j != i; ++j)
                        if (std::min((i->normal - j->normal).norm(), (i->normal + j->normal).norm())
                            > equivalentNormalTolerance) result.ambiguous = true;
                }
                return result;
            }
        };

        void validate_query(const Vec3 &origin, const Vec3 &direction, double tMin, double tMax) {
            if (!origin.allFinite() || !direction.allFinite() || std::abs(direction.norm() - 1) > 1e-8 ||
                !std::isfinite(tMin) || tMin < 0 || !(tMax >= 0))
                throw std::invalid_argument("Scene query requires finite origin, unit direction and nonnegative limits");
        }
    } // namespace

    void detail::SceneData::build_bvh() {
        const auto count = scene.surfaces().size();
        if (!count) return;
        boxes.reserve(count);
        for (const auto &surface : scene.surfaces()) boxes.push_back(bounds(surface));
        order.resize(count);
        std::iota(order.begin(), order.end(), std::size_t{0});
        build(*this, 0, count);
    }

    std::optional<SurfaceHit> CompiledScene::closest_hit(const Vec3 &origin, const Vec3 &direction,
                                                         double tMin, double tMax) const {
        validate_query(origin, direction, tMin, tMax);
        auto hit = data_->accelerate ? Query{*data_, origin, direction, tMin, tMax, false}.nearest()
                                     : nearest_surface(origin, direction, scene().surfaces(), tMin, tMax);
        if (hit) {
            const auto &materials = scene().materials();
            for (auto id : hit->coincidentSurfaces)
                if (!materials[hit->surfaceIndex].equivalent(materials[id])) hit->ambiguous = true;
        }
        return hit;
    }

    bool CompiledScene::occluded(const Vec3 &origin, const Vec3 &direction, double tMin, double tMax) const {
        validate_query(origin, direction, tMin, tMax);
        if (!data_->accelerate)
            return nearest_surface(origin, direction, scene().surfaces(), tMin, tMax).has_value();
        return !data_->nodes.empty() && Query{*data_, origin, direction, tMin, tMax, true}.visit(0);
    }
} // namespace rt
