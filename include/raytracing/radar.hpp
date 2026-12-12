#pragma once
#include "channel.hpp"

namespace rt {
    // V is projected up and H = V cross look. Both look directions point
    // from their antenna towards the target. Matrix rows are outgoing V,H.
    struct PointTarget {
        Vec3 position;
        Eigen::Matrix2cd scatteringM; // complex field amplitude in metres
        Vec3 up = Vec3::UnitZ();

        static PointTarget from_rcs(Vec3 position, double rcsM2, double phaseRad);
    };

    struct RadarEcho {
        double delayS;
        bool visible;
        std::vector<Complex> values; // dimensionless matched-port transfer
        std::vector<Complex> fields; // raw Cartesian E, [frequency,xyz]
    };

    // Direct vacuum legs only. Optional scene tests both legs for blockage.
    RadarEcho radar_echo(const Transmitter &tx, const Receiver &rx, const PointTarget &target,
                         const std::vector<double> &frequenciesHz, const CompiledScene *scene = nullptr);
} // namespace rt
