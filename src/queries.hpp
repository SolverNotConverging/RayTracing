#pragma once
#include <raytracing/scene.hpp>
#include <raytracing/refinement.hpp>
#include <raytracing/spreading.hpp>
#include <raytracing/tracing.hpp>

namespace rt::detail {
    // The public low-level functions work on an uncompiled vector. The solver
    // uses the same algorithms with a shared index and material-aware patch IDs.
    struct QueryScene {
        const std::vector<Surface> &surfaces;
        const CompiledScene *compiled = nullptr;

        std::optional<SurfaceHit> closest(const Vec3 &origin, const Vec3 &direction,
                                          double low, double high = infinity) const {
            return compiled ? compiled->closest_hit(origin, direction, low, high)
                            : nearest_surface(origin, direction, surfaces, low, high);
        }

        std::size_t patch(std::size_t id) const {
            return compiled ? compiled->patch_ids().at(id) : id;
        }

        // tMin suppresses numerical re-hits only on the previous patch.
        // Blanket exclusion of the first tMin metres would leak through a
        // distinct nearby wall, especially on the first leg from Tx.
        std::optional<SurfaceHit> segment(const Vec3 &origin, const Vec3 &direction,
                                          double tMin, double high, std::optional<std::size_t> previous) const {
            if (!compiled) return closest(origin, direction, tMin, high);
            auto hit = compiled->closest_hit(origin, direction, 0, high);
            while (previous && hit && hit->distance <= tMin && patch(hit->surfaceIndex) == patch(*previous))
                hit = compiled->closest_hit(origin, direction, hit->distance, high);
            return hit;
        }
    };

    SequenceEvaluation replay(const Vec3 &tx, const Vec3 &direction, const Vec3 &rx, QueryScene scene,
                              const std::vector<std::size_t> &sequence, double tMin);
    RefinementResult refine(const Vec3 &tx, const Vec3 &direction, const Vec3 &rx, QueryScene scene,
                            const std::vector<std::size_t> &sequence, const RefinementOptions &options);
    SpreadingResult spread(const Vec3 &tx, const Vec3 &direction, const Vec3 &rx, QueryScene scene,
                           const std::vector<std::size_t> &sequence, const SpreadingOptions &options);
    // A view onto the prefix and the distance to sphere entry. Copy geometry
    // only if a newly discovered candidate needs to retain it.
    using Reception = std::function<void(const TracedRay &, double)>;
    TraceResult trace(TracedRay &ray, QueryScene scene, const Vec3 &rx, double radius, const TraceOptions &options,
                      const Reception &onReception);
} // namespace rt::detail
