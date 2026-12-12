#include <raytracing/spreading.hpp>
#include "queries.hpp"

#include <Eigen/SVD>
#include <cmath>
#include <algorithm>
#include <stdexcept>

namespace rt {
namespace {
using Bundle = Eigen::Matrix<double, 3, 2>;

// On each straight segment det(X+s V) is quadratic. Count its real zeros
// with multiplicity; exclude the source/segment start and final receiver.
unsigned int segment_foci(const Bundle &x, const Bundle &v, const Vec3 &k,
                          double length, bool includeEnd) {
    const Vec3 u = k.unitOrthogonal(), w = k.cross(u);
    Eigen::Matrix2d a, b;
    a.row(0) = u.transpose() * x; a.row(1) = w.transpose() * x;
    b.row(0) = length * u.transpose() * v; b.row(1) = length * w.transpose() * v;
    const long double c0 = a.determinant(), c2 = b.determinant();
    const long double c1 = a(0,0)*b(1,1)+b(0,0)*a(1,1)-a(0,1)*b(1,0)-b(0,1)*a(1,0);
    const long double scale = std::max({std::abs(c0),std::abs(c1),std::abs(c2)});
    const long double eps = 64 * std::numeric_limits<double>::epsilon();
    const auto inside = [&](long double t) {
        return t > eps && (includeEnd ? t <= 1+eps : t < 1-eps);
    };
    if (scale == 0) throw std::runtime_error("Degenerate ray bundle along a segment");
    if (std::abs(c2) <= eps*scale)
        return std::abs(c1) > eps*scale && inside(-c0/c1) ? 1u : 0u;
    const long double discriminant = c1*c1-4*c2*c0;
    const long double tolerance = eps*(c1*c1+std::abs(4*c2*c0));
    if (discriminant < -tolerance) return 0;
    if (std::abs(discriminant) <= tolerance) return inside(-c1/(2*c2)) ? 2u : 0u;
    const long double q = -0.5L*(c1+std::copysign(std::sqrt(discriminant),c1));
    return static_cast<unsigned int>(inside(q/c2)) + static_cast<unsigned int>(inside(c0/q));
}

struct Transport {
    Bundle endpoint;
    unsigned int caustics;
};

// Differentiate both intersection time and reflected direction. The bundle
// is parameterized by an infinitesimal change of launch direction at fixed
// total arclength. Projection onto the final transverse plane removes the
// corresponding longitudinal correction at the receiver.
Transport transport(const SequenceEvaluation &path, const Vec3 &launch,
                    const Vec3 &u, const Vec3 &v, const std::vector<Surface> &surfaces) {
    Bundle x = Bundle::Zero(), d;
    d.col(0)=u; d.col(1)=v;
    Vec3 k=launch;
    unsigned int count=0;
    for (const auto &hit : path.reflections) {
        count += segment_foci(x,d,k,hit.segmentDistance,true);
        x += hit.segmentDistance*d;
        const Vec3 n=hit.normal;
        const double cosine=n.dot(k);
        if (std::abs(cosine)<1e-12) throw std::runtime_error("Grazing variational reflection");
        const Eigen::RowVector2d dt=-(n.transpose()*x)/cosine;
        const Bundle q=x+k*dt;
        const Eigen::Matrix3d shape=curvature(surfaces[hit.surfaceIndex],hit.position,n);
        const Bundle dn=shape*q;
        d=(d-2*(n*(n.transpose()*d+k.transpose()*dn)+cosine*dn)).eval();
        k=(k-2*cosine*n).eval();
        x=q-k*dt;
        if (!x.allFinite() || !d.allFinite()) throw std::runtime_error("Variational transport overflow");
    }
    const double distance = path.receiver->finalSegmentDistance;
    return {x + distance * d, count + segment_foci(x, d, k, distance, false)};
}
}

SpreadingResult calculate_spreading(
    const Vec3 &transmitterPosition, const Vec3 &launchDirection,
    const Vec3 &receiverPosition, const std::vector<Surface> &surfaces,
    const std::vector<std::size_t> &surfaceSequence, const SpreadingOptions &options) {
    return detail::spread(transmitterPosition, launchDirection, receiverPosition, {surfaces}, surfaceSequence, options);
}

SpreadingResult detail::spread(
    const Vec3 &transmitterPosition, const Vec3 &launchDirection,
    const Vec3 &receiverPosition, QueryScene scene, const std::vector<std::size_t> &surfaceSequence,
    const SpreadingOptions &options) {
    const auto &surfaces = scene.surfaces;
    const auto central = replay(transmitterPosition, launchDirection,
                                receiverPosition, scene, surfaceSequence, options.tMin);
    SpreadingResult result;
    if (central.status != SequenceStatus::Valid || !central.receiver ||
        central.receiver->missDistance > options.receiverTolerance)
        return result;

    result.launchU = launchDirection.unitOrthogonal();
    result.launchV = launchDirection.cross(result.launchU).normalized();
    const Vec3 planeNormal = central.finalDirection;
    result.receiverU = planeNormal.unitOrthogonal();
    result.receiverV = planeNormal.cross(result.receiverU).normalized();

    // Unfolding a smooth planar sequence is an isometry. The two tangent
    // directions rotate with every reflection and stretch by the total length.
    // Real patch boundaries have already been rejected during refinement.
    // Keep the independent finite difference implementation for raw queries.
    if (scene.compiled && std::none_of(surfaceSequence.begin(), surfaceSequence.end(), [&](auto index) {
            return std::holds_alternative<Sphere>(surfaces[index]) ||
                   std::holds_alternative<Cylinder>(surfaces[index]);
        })) {
        Vec3 u = result.launchU, v = result.launchV;
        for (const auto &hit : central.reflections) {
            u = reflected_direction(u, hit.normal);
            v = reflected_direction(v, hit.normal);
        }
        const double length = central.receiver->pathDistance;
        result.jacobian << result.receiverU.dot(u), result.receiverU.dot(v),
                           result.receiverV.dot(u), result.receiverV.dot(v);
        result.jacobian *= length;
        result.singularValues.setConstant(length);
        result.areaPerSolidAngle = length * length;
        if (length <= options.minimumSingularValue) {
            result.status = SpreadingStatus::Caustic;
            return result;
        }
        result.fieldFactor = options.referenceDistance / length;
        result.status = SpreadingStatus::Valid;
        return result;
    }

    if (scene.compiled) {
        result.status = SpreadingStatus::UnstableDerivative;
        try {
            const auto bundle = transport(central, launchDirection, result.launchU, result.launchV, surfaces);
            result.causticCount = bundle.caustics;
            result.jacobian.row(0) = result.receiverU.transpose() * bundle.endpoint;
            result.jacobian.row(1) = result.receiverV.transpose() * bundle.endpoint;
        } catch (const std::runtime_error &) {
            // A grazing hit, degenerate bundle or overflow is local to this path.
            return result;
        }
        if (!result.jacobian.allFinite()) return result;
        result.singularValues = Eigen::JacobiSVD<Eigen::Matrix2d>(result.jacobian).singularValues();
        result.areaPerSolidAngle = std::abs(result.jacobian.determinant());
        if (result.singularValues[1] <= options.minimumSingularValue ||
            result.singularValues[1] <= options.minimumSingularValueRatio * result.singularValues[0]) {
            result.status = SpreadingStatus::Caustic;
            return result;
        }
        const double factor = options.referenceDistance / std::sqrt(result.areaPerSolidAngle);
        if (!std::isfinite(factor) || factor <= 0) return result;
        result.fieldFactor = factor;
        result.status = SpreadingStatus::Valid;
        return result;
    }

    const auto coordinates = [&](double alpha, double beta) -> std::optional<Eigen::Vector2d> {
        const Vec3 direction = (launchDirection + alpha * result.launchU + beta * result.launchV).normalized();
        const auto trial = replay(transmitterPosition, direction, receiverPosition,
                                  scene, surfaceSequence, options.tMin);
        // The closest-point visibility interval may differ from the fixed-plane
        // interval. Recheck visibility below against the actual plane distance.
        if ((trial.status != SequenceStatus::Valid && trial.status != SequenceStatus::FinalSegmentBlocked) ||
            trial.reflections.size() != surfaceSequence.size())
            return std::nullopt;
        const double denominator = trial.finalDirection.dot(planeNormal);
        if (denominator <= 1e-8) return std::nullopt;
        const double distance = (receiverPosition - trial.finalOrigin).dot(planeNormal) / denominator;
        if (!std::isfinite(distance) || distance < 0.0) return std::nullopt;
        if (distance > options.tMin && scene.closest(trial.finalOrigin, trial.finalDirection, options.tMin, distance))
            return std::nullopt;
        const Vec3 offset = trial.finalOrigin + distance * trial.finalDirection - receiverPosition;
        Eigen::Vector2d value{result.receiverU.dot(offset), result.receiverV.dot(offset)};
        if (!value.allFinite()) return std::nullopt;
        return value;
    };
    const auto derivative = [&](double h) -> std::optional<Eigen::Matrix2d> {
        const auto pu = coordinates(h, 0), mu = coordinates(-h, 0);
        const auto pv = coordinates(0, h), mv = coordinates(0, -h);
        if (!pu || !mu || !pv || !mv) return std::nullopt;
        Eigen::Matrix2d j;
        j.col(0) = (*pu - *mu) / (2.0 * h);
        j.col(1) = (*pv - *mv) / (2.0 * h);
        if (!j.allFinite()) return std::nullopt;
        return j;
    };

    double h = options.angularStep;
    result.status = SpreadingStatus::InvalidPerturbation;
    for (int attempt = 0; attempt <= options.maxStepHalvings; ++attempt, h *= 0.5) {
        const auto coarse = derivative(h), fine = derivative(h * 0.5);
        if (!coarse || !fine) continue;
        result.status = SpreadingStatus::UnstableDerivative;
        result.jacobian = *fine;
        result.angularStep = h * 0.5;
        result.derivativeDifference = (*coarse - *fine).norm();
        result.singularValues = Eigen::JacobiSVD<Eigen::Matrix2d>(*fine).singularValues();
        result.areaPerSolidAngle = std::abs(fine->determinant());
        if (result.derivativeDifference > options.absoluteDerivativeTolerance +
            options.relativeDerivativeTolerance * fine->norm())
            continue;
        // A large singular value must not hide uncertainty in a small one.
        const Eigen::Vector2d coarseSingularValues = Eigen::JacobiSVD<Eigen::Matrix2d>(*coarse).singularValues();
        bool stable = true;
        for (int i = 0; i < 2; ++i)
            stable = stable && std::abs(coarseSingularValues[i] - result.singularValues[i]) <=
                     options.absoluteDerivativeTolerance + options.relativeDerivativeTolerance * result.
                     singularValues[i];
        if (!stable) continue;
        if (result.singularValues[1] <= options.minimumSingularValue ||
            result.singularValues[1] <= options.minimumSingularValueRatio * result.singularValues[0]) {
            result.status = SpreadingStatus::Caustic;
            return result;
        }
        const double factor = options.referenceDistance / std::sqrt(result.areaPerSolidAngle);
        if (!std::isfinite(factor) || factor <= 0) return result;
        result.fieldFactor = factor;
        result.causticCount = transport(central, launchDirection, result.launchU, result.launchV, surfaces).caustics;
        result.status = SpreadingStatus::Valid;
        return result;
    }
    return result;
}
} // namespace rt
