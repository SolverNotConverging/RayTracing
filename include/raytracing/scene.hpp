#pragma once
#include "geometry.hpp"
#include "material.hpp"
#include <memory>

namespace rt {
    // Reflecting sheets and curved surfaces, each the boundary of a half-space
    // of its material. Indices remain stable when further surfaces are added.
    class Scene {
    public:
        std::size_t add(Surface surface, Material material);
        const std::vector<Surface> &surfaces() const { return surfaces_; }
        const std::vector<Material> &materials() const { return materials_; }

    private:
        std::vector<Surface> surfaces_;
        std::vector<Material> materials_;
    };

    namespace detail { struct SceneData; }
    struct Wedge;

    // Immutable snapshot. A patch ID is the smallest primitive index in a
    // connected component of coplanar, electromagnetically equivalent faces.
    class CompiledScene {
    public:
        explicit CompiledScene(const Scene &scene, bool useBvh = true);
        const Scene &scene() const;
        const std::vector<std::size_t> &patch_ids() const;
        const std::vector<std::size_t> &planar_patches() const;
        const std::vector<Wedge> &edges(std::vector<std::string> *warnings = nullptr) const;
        bool has_curved_surfaces() const;
        bool on_boundary(std::size_t index, const Vec3 &point) const;

        // Unit directions, distances in (tMin,tMax]. Include every tie with
        // the actual nearest hit. Unlike a raw geometry query, an unresolved
        // material junction is also ambiguous.
        std::optional<SurfaceHit> closest_hit(const Vec3 &origin, const Vec3 &direction,
                                              double tMin = 1e-8, double tMax = infinity) const;
        bool occluded(const Vec3 &origin, const Vec3 &direction,
                      double tMin = 1e-8, double tMax = infinity) const;

    private:
        std::shared_ptr<const detail::SceneData> data_;
    };

    CompiledScene compile_scene(const Scene &scene, bool useBvh = true);
} // namespace rt
