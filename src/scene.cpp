#include "scene_data.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace rt {
    namespace {
        using detail::Plane;
        constexpr double weld = 1e-9; // same distance tolerance as planar face intersections

        template<class Action>
        void edges(const Plane &p, Action action) {
            for (std::size_t i = 0; i < p.vertices.size(); ++i)
                action(p.vertices[i], p.vertices[(i + 1) % p.vertices.size()]);
        }

        enum class Contact { Disjoint, Seam, Overlap };

        // Separating-axis test in the common plane. A shared vertex alone
        // does not make a two-sided neighbourhood for either face.
        Contact polygons(const Plane &a, const Plane &b) {
            double least = infinity;
            auto project = [&](const Plane &p) {
                edges(p, [&](const Vec3 &v, const Vec3 &w) {
                    const Vec3 axis = p.normal.cross(w - v).normalized();
                    const auto interval = [&](const Plane &face) {
                        double low = infinity, high = -infinity;
                        for (const auto &point : face.vertices) {
                            const double distance = axis.dot(point - v);
                            low = std::min(low, distance);
                            high = std::max(high, distance);
                        }
                        return std::pair{low, high};
                    };
                    auto [loA, hiA] = interval(a);
                    auto [loB, hiB] = interval(b);
                    least = std::min(least, std::min(hiA, hiB) - std::max(loA, loB));
                });
            };
            project(a);
            project(b);
            if (least > weld) return Contact::Overlap;
            if (least < -weld) return Contact::Disjoint;
            bool shared = false;
            edges(a, [&](const Vec3 &v, const Vec3 &w) {
                const Vec3 axis = (w - v).normalized();
                edges(b, [&](const Vec3 &x, const Vec3 &y) {
                    if (axis.cross(x - v).norm() > weld || axis.cross(y - v).norm() > weld) return;
                    double s = axis.dot(x - v), t = axis.dot(y - v);
                    if (s > t) std::swap(s, t);
                    if (std::min(t, (w - v).norm()) - std::max(s, 0.) > weld) shared = true;
                });
            });
            return shared ? Contact::Seam : Contact::Disjoint;
        }

        Contact contact(const Plane &a, const Plane &b) {
            if (a.normal.cross(b.normal).norm() > 1e-10 ||
                std::abs(a.normal.dot(a.base - b.base)) > weld) return Contact::Disjoint;
            for (const auto &p : a.vertices)
                if (std::abs(b.normal.dot(p - b.base)) > weld) return Contact::Disjoint;
            for (const auto &p : b.vertices)
                if (std::abs(a.normal.dot(p - a.base)) > weld) return Contact::Disjoint;
            if (!a.radius && !b.radius) return polygons(a, b);
            if (a.radius && b.radius)
                return (a.base - b.base).norm() < a.radius + b.radius - weld
                       ? Contact::Overlap : Contact::Disjoint;
            const auto &disk = a.radius ? a : b;
            const auto &polygon = a.radius ? b : a;
            double distance = infinity;
            bool inside = true;
            edges(polygon, [&](const Vec3 &v, const Vec3 &w) {
                const Vec3 d = w - v, q = disk.base - v;
                inside &= polygon.normal.cross(d).dot(q) >= 0;
                distance = std::min(distance, (q - std::clamp(q.dot(d) / d.squaredNorm(), 0., 1.) * d).norm());
            });
            return inside || distance < disk.radius - weld ? Contact::Overlap : Contact::Disjoint;
        }

        // Determine which infinitesimal directions at the hit stay inside
        // this polygon. Nonactive edges impose no local constraint.
        bool constraints(const Plane &face, const Vec3 &point, std::vector<Vec3> &inward) {
            if (face.radius) {
                const Vec3 radial = face.base - point;
                const double distance = radial.norm();
                if (distance > face.radius + weld) return false;
                if (distance >= face.radius - weld && distance > 0) inward.push_back(radial / distance);
                return true;
            }
            bool inside = true;
            edges(face, [&](const Vec3 &v, const Vec3 &w) {
                const Vec3 n = face.normal.cross(w - v).normalized();
                const double distance = n.dot(point - v);
                if (distance < -weld) inside = false;
                if (distance <= weld) inward.push_back(n);
            });
            return inside;
        }

        // Cover all open angular sectors between successive constraint lines.
        // Handles T junctions and fans of triangles around a common vertex.
        bool boundary(const detail::SceneData &data, std::size_t index, const Vec3 &point) {
            const Vec3 u = data.planes[index]->normal.unitOrthogonal();
            const Vec3 v = data.planes[index]->normal.cross(u);
            std::vector<std::vector<Vec3>> cones;
            std::vector<double> angles;
            for (auto id : data.members[data.patches[index]]) {
                std::vector<Vec3> inward;
                if (!constraints(*data.planes[id], point, inward)) continue;
                if (inward.empty()) return false;
                for (const auto &n : inward) {
                    const double angle = std::atan2(n.dot(v), n.dot(u));
                    angles.push_back(std::fmod(angle + 1.5 * pi, 2 * pi));
                    angles.push_back(std::fmod(angle + 2.5 * pi, 2 * pi));
                }
                cones.push_back(std::move(inward));
            }
            if (angles.empty()) return true;
            std::sort(angles.begin(), angles.end());
            angles.push_back(angles.front() + 2 * pi);
            for (std::size_t i = 1; i < angles.size(); ++i) {
                if (angles[i] - angles[i - 1] <= 1e-12) continue;
                const double angle = (angles[i] + angles[i - 1]) / 2;
                const Vec3 direction = std::cos(angle) * u + std::sin(angle) * v;
                if (std::none_of(cones.begin(), cones.end(), [&](const auto &cone) {
                    return std::all_of(cone.begin(), cone.end(),
                                       [&](const Vec3 &n) { return n.dot(direction) >= -1e-12; });
                })) return true;
            }
            return false;
        }
    } // namespace

    std::optional<detail::Plane> detail::plane_of(const Surface &surface) {
        if (auto s = std::get_if<Rectangle>(&surface)) {
            const Vec3 a = s->halfWidth * s->u, b = s->halfHeight * s->v;
            return Plane{s->center, s->u.cross(s->v).normalized(),
                         {s->center - a - b, s->center + a - b, s->center + a + b, s->center - a + b}};
        }
        if (auto s = std::get_if<Triangle>(&surface))
            return Plane{s->a, (s->b - s->a).cross(s->c - s->a).normalized(), {s->a, s->b, s->c}};
        if (auto s = std::get_if<Disk>(&surface))
            return Plane{s->center, s->normal.normalized(), {}, s->radius};
        return std::nullopt;
    }

    detail::SceneData::SceneData(const Scene &source, bool useBvh) : scene(source), accelerate(useBvh) {
        build_bvh();
        const auto count = scene.surfaces().size();
        patches.resize(count);
        std::iota(patches.begin(), patches.end(), std::size_t{0});
        members.resize(count);
        planes.reserve(count);
        for (const auto &surface : scene.surfaces()) planes.push_back(plane_of(surface));
        const auto root = [&](std::size_t i) {
            while (patches[i] != i) {
                patches[i] = patches[patches[i]];
                i = patches[i];
            }
            return i;
        };
        // Reuse the spatial index to avoid all-pairs comparisons at compile time.
        for (std::size_t i = 0; i < count; ++i) {
            if (!planes[i]) {
                curved = true;
                continue;
            }
            const auto visit = [&](auto &&self, std::size_t index) -> void {
                const auto &node = nodes[index];
                if (!node.box.overlaps(boxes[i])) return;
                if (node.left) {
                    self(self, node.left);
                    self(self, node.right);
                    return;
                }
                for (auto k = node.first; k < node.end; ++k) {
                    const auto j = order[k];
                    if (j >= i || !planes[j] || !boxes[i].overlaps(boxes[j])) continue;
                    const auto relation = contact(*planes[i], *planes[j]);
                    if (relation == Contact::Disjoint) continue;
                    if (!scene.materials()[i].equivalent(scene.materials()[j])) {
                        if (relation == Contact::Overlap)
                            throw std::invalid_argument("Overlapping coplanar surfaces " + std::to_string(j)
                                                        + " and " + std::to_string(i) + " have different materials");
                        continue;
                    }
                    const auto a = root(i), b = root(j);
                    patches[std::max(a, b)] = std::min(a, b);
                }
            };
            visit(visit, 0);
        }
        for (std::size_t i = 0; i < count; ++i) {
            patches[i] = root(i);
            if (planes[i] && patches[i] == i) planar.push_back(i);
            members[patches[i]].push_back(i);
        }
    }

    CompiledScene::CompiledScene(const Scene &scene, bool useBvh)
        : data_(std::make_shared<detail::SceneData>(scene, useBvh)) {}
    const Scene &CompiledScene::scene() const { return data_->scene; }
    const std::vector<std::size_t> &CompiledScene::patch_ids() const { return data_->patches; }
    const std::vector<std::size_t> &CompiledScene::planar_patches() const { return data_->planar; }
    bool CompiledScene::has_curved_surfaces() const { return data_->curved; }

    bool CompiledScene::on_boundary(std::size_t index, const Vec3 &point) const {
        const auto &surface = scene().surfaces().at(index);
        if (edge_distance(surface, point) > weld) return false;
        if (!data_->planes[index] || data_->members[data_->patches[index]].size() == 1) return true;
        return boundary(*data_, index, point);
    }

    CompiledScene compile_scene(const Scene &scene, bool useBvh) { return CompiledScene(scene, useBvh); }
} // namespace rt
