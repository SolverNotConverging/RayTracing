#pragma once
#include "field.hpp"
#include <string>

namespace rt {
    class CompiledScene;
    struct SimulationResult;

    // Looking along the tangent, phi increases from radial0 toward tangent x radial0.
    // Endpoints delimit the open interval on which the local wedge model applies.
    struct Wedge {
        Vec3 start, end, radial0;
        double exteriorAngle; // radians, 2 pi for a PEC sheet
        std::vector<std::size_t> faces;
    };

    struct DiffractionPath {
        Vec3 tx, point, rx, tangent;
        double incidentLength, outgoingLength, phiIncident, phiOutgoing, sinBeta;
        Wedge edge;
        // One optional planar image, on either side of the edge.
        std::optional<SequenceReflection> before, after;
    };

    struct DiffractionCoefficients {
        Complex soft, hard; // electric field parallel / perpendicular to projected edge
    };

    Complex utd_transition(double x);
    DiffractionCoefficients pec_diffraction(double k, double reducedDistance, double sinBeta,
                                             double exteriorAngle, double phiIncident, double phiOutgoing);

    std::vector<Wedge> pec_edges(const CompiledScene &scene, std::vector<std::string> *warnings = nullptr);
    std::optional<DiffractionPath> stationary_edge_path(const Wedge &edge, const Vec3 &tx, const Vec3 &rx,
                                                       double tolerance = 1e-8);
    PathField diffracted_field(const DiffractionPath &path, const Vec3C &sourceRE,
                               const FieldOptions &options, const std::vector<Material> &materials = {});
    void append_diffractions(SimulationResult &result, const CompiledScene &scene);
} // namespace rt
