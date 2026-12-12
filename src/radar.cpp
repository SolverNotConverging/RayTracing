#include <raytracing/radar.hpp>
#include <stdexcept>

namespace rt {
    namespace {
        Eigen::Matrix<double, 3, 2> basis(const Vec3 &look, Vec3 up) {
            Vec3 v = up - up.dot(look) * look;
            if (v.norm() < 1e-10) {
                Eigen::Index index;
                look.cwiseAbs().minCoeff(&index);
                v = Vec3::Unit(index) - look[index] * look;
            }
            v.normalize();
            Eigen::Matrix<double, 3, 2> result;
            result.col(0) = v;
            result.col(1) = v.cross(look);
            return result;
        }
    }

    PointTarget PointTarget::from_rcs(Vec3 position, double rcsM2, double phaseRad) {
        if (!(rcsM2 >= 0 && std::isfinite(rcsM2) && std::isfinite(phaseRad)))
            throw std::invalid_argument("Expected nonnegative finite RCS and a finite phase");
        return {position, Eigen::Matrix2cd::Identity() * std::polar(std::sqrt(rcsM2 / (4 * pi)), phaseRad)};
    }

    RadarEcho radar_echo(const Transmitter &tx, const Receiver &rx, const PointTarget &target,
                         const std::vector<double> &f, const CompiledScene *scene) {
        const Vec3 a = target.position - tx.position, b = target.position - rx.position;
        const double rt = a.norm(), rr = b.norm(), up = target.up.norm();
        if (!(rt > 0 && rr > 0 && up > 0 && std::isfinite(rt + rr) && std::isfinite(up)) ||
            !target.scatteringM.allFinite() || f.empty())
            throw std::invalid_argument("Invalid target, coincident port or empty sweep");
        const Vec3 launch = a / rt, look = b / rr;
        const Eigen::Matrix3cd scatter = basis(look, target.up / up) * target.scatteringM *
                                         basis(launch, target.up / up).transpose();
        const bool clear = !scene || (visible(*scene, tx.position, target.position) &&
                                      visible(*scene, target.position, rx.position));
        RadarEcho echo{(rt + rr) / speedOfLight, clear, {}, {}};
        echo.values.resize(f.size());
        echo.fields.resize(3 * f.size());
        for (std::size_t i = 0; i < f.size(); ++i) {
            const double hz = f[i];
            if (!(hz > 0 && std::isfinite(hz))) throw std::invalid_argument("Expected positive frequencies in Hz");
            tx.antenna.validate(hz);
            rx.antenna.validate(hz);
            if (!clear) continue;
            const Complex phase = std::polar(1., 2 * pi * std::remainder(hz * echo.delayS, 1.));
            const Vec3C field = scatter * tx.antenna.farfield(launch, hz) * (phase / (rt * rr));
            const double factor = speedOfLight / (4 * pi * hz) *
                                  std::sqrt(2 * pi / (freeSpaceImpedance * tx.antenna.reference_power(hz)));
            echo.values[i] = factor * rx.antenna.receive(look, field, hz);
            if (!std::isfinite(std::abs(echo.values[i])) || !field.allFinite())
                throw std::runtime_error("Nonfinite target response");
            for (int k = 0; k < 3; ++k) echo.fields[3 * i + k] = field[k];
        }
        return echo;
    }
} // namespace rt
