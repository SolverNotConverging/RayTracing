#pragma once
#include <raytracing/scene.hpp>
#include <raytracing/diffraction.hpp>
#include <mutex>

namespace rt::detail {
    struct Bounds {
        Vec3 low = Vec3::Constant(infinity);
        Vec3 high = Vec3::Constant(-infinity);
        bool overlaps(const Bounds &other) const {
            return (low.array() <= other.high.array()).all() && (other.low.array() <= high.array()).all();
        }
    };

    struct Node {
        Bounds box;
        std::size_t first, end; // half-open range of primitive IDs in 'order'
        std::size_t left = 0, right = 0; // zero for leaves
    };

    struct Plane {
        Vec3 base, normal;
        // Convex perimeter in winding order. A disk has a radius instead.
        std::vector<Vec3> vertices;
        double radius = 0;
    };

    struct SceneData {
        explicit SceneData(const Scene &scene, bool useBvh);
        Scene scene;
        bool accelerate;
        std::vector<Bounds> boxes;
        std::vector<std::size_t> order;
        std::vector<Node> nodes;
        std::vector<std::optional<Plane>> planes;
        std::vector<std::size_t> patches, planar;
        std::vector<std::vector<std::size_t>> members;
        bool curved = false;
        mutable std::once_flag edgeInit;
        mutable std::vector<Wedge> edges;
        mutable std::vector<std::string> edgeWarnings;
        void build_bvh();
    };

    std::optional<Plane> plane_of(const Surface &surface);
} // namespace rt::detail
