#include <raytracing/sequence.hpp>
#include "queries.hpp"

#include <algorithm>

namespace rt {
SequenceEvaluation evaluate_sequence(
    const Vec3 &transmitterPosition,
    const Vec3 &launchDirection,
    const Vec3 &receiverPosition,
    const std::vector<Surface> &surfaces,
    const std::vector<std::size_t> &surfaceSequence,
    double tMin) {
    return detail::replay(transmitterPosition, launchDirection, receiverPosition, {surfaces}, surfaceSequence, tMin);
}

SequenceEvaluation detail::replay(
    const Vec3 &transmitterPosition, const Vec3 &launchDirection, const Vec3 &receiverPosition,
    QueryScene scene, const std::vector<std::size_t> &surfaceSequence, double tMin) {
    SequenceEvaluation result;
    result.finalOrigin = transmitterPosition;
    result.finalDirection = launchDirection;
    result.reflections.reserve(surfaceSequence.size());
    double reflectedDistance = 0.0;
    std::optional<std::size_t> previous;

    for (std::size_t expectedIndex: surfaceSequence) {
        // Query the full scene: intersecting only the expected object could
        // incorrectly let a trial pass through another reflector.
        const auto hit = scene.segment(result.finalOrigin, result.finalDirection, tMin, infinity, previous);
        if (!hit) {
            result.status = SequenceStatus::MissedSurface;
            return result;
        }
        if (hit->ambiguous) {
            result.finalOrigin += hit->distance * result.finalDirection;
            result.status = SequenceStatus::AmbiguousHit;
            result.blockingSurface = hit->surfaceIndex;
            return result;
        }
        // A Newton or spreading perturbation can cross an interior mesh seam.
        // Keep the actual primitive for normals, curvature and field transport.
        const auto match = std::find_if(hit->coincidentSurfaces.begin(), hit->coincidentSurfaces.end(),
            [&](auto id) { return scene.patch(id) == scene.patch(expectedIndex); });
        if (match == hit->coincidentSurfaces.end() ||
            (scene.compiled && scene.patch(hit->surfaceIndex) != scene.patch(expectedIndex))) {
            result.status = SequenceStatus::UnexpectedSurface;
            result.blockingSurface = hit->surfaceIndex;
            return result;
        }

        result.finalOrigin += hit->distance * result.finalDirection;
        reflectedDistance += hit->distance;
        const auto id = scene.patch(hit->surfaceIndex) == scene.patch(expectedIndex) ? hit->surfaceIndex : *match;
        result.reflections.push_back({id, result.finalOrigin, hit->normal, hit->distance, scene.patch(id)});
        previous = id;
        result.finalDirection = (result.finalDirection -
                                  2.0 * result.finalDirection.dot(hit->normal) * hit->normal).normalized();
    }

    // Orthogonal projection onto the final ray's supporting line.
    const double finalDistance = result.finalDirection.dot(receiverPosition - result.finalOrigin);
    if (finalDistance < 0.0) {
        result.status = SequenceStatus::ReceiverBehind;
        return result;
    }
    const Vec3 closestPoint = result.finalOrigin + finalDistance * result.finalDirection;
    const Vec3 residual = closestPoint - receiverPosition;
    result.receiver = ReceiverApproach{
        closestPoint, residual, residual.norm(), finalDistance, reflectedDistance + finalDistance
    };

    // Visibility is checked along the actual trial ray, up to its closest point.
    // An off-axis trial is not connected to Rx by an artificial extra segment.
    if (finalDistance > 0) {
        const auto blocker = scene.segment(result.finalOrigin, result.finalDirection, tMin, finalDistance, previous);
        if (blocker) {
            result.status = blocker->ambiguous ? SequenceStatus::AmbiguousHit : SequenceStatus::FinalSegmentBlocked;
            result.blockingSurface = blocker->surfaceIndex;
        }
    }
    return result;
}
} // namespace rt
