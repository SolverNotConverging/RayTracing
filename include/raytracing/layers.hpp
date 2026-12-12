#pragma once
#include "solver.hpp"

// Plane-parallel dielectric transmission. Stack::plane_wave sums all internal
// waves. Point paths instead enumerate distinct transmitted ray histories.
namespace rt::layers {
    struct Layer {
        double thickness; // normal thickness, metres
        Material material;
    };

    struct Path {
        std::vector<Vec3> vertices;  // Tx, crossings, Rx
        std::vector<int> regions;    // segment indices into the original stack, -1 outside
        Vec3 direction, sAxis;       // exterior propagation direction and TE basis
        double opticalPath = 0, delay = 0;
        double spreading = 0;       // 1/sqrt(dA_rx / dOmega_tx), in inverse metres
        int internalReflections = 0;
        Complex s, p;               // include phase, attenuation and spreading

        Vec3C field(const Vec3C &sourceFarfield) const;
    };

    struct Response {
        std::vector<Complex> values;
        // Geometry at the first tone and path-major data exist only when
        // the same set of region histories reaches the receiver at every tone.
        bool aligned = true;
        std::vector<Path> paths;
        std::vector<Complex> contributions, fields;
    };

    class Stack {
    public:
        // front.u x front.v points from the first layer into the remaining stack.
        // The exterior is the same lossless dielectric on both sides.
        Stack(Rectangle front, std::vector<Layer> layers, Material background = {});
        const Rectangle &front() const { return front_; }
        const std::vector<Layer> &layers() const { return layers_; }
        const Material &background() const { return background_; }
        double thickness() const { return thickness_; }

        // Laterally infinite layers. Complex amplitude ratios referenced to
        // the first and last boundary planes at identical transverse coordinates.
        Fresnel plane_wave(double cosIncidence, double frequencyHz) const;

        // Point endpoints on opposite sides. A ray is discarded if any crossing
        // falls outside the common rectangle. No side-wall or edge contributions.
        std::vector<Path> paths(const Vec3 &tx, const Vec3 &rx, double frequencyHz,
                                int maxInternalReflections = 0) const;
        Response frequency_response(const Transmitter &tx, const Receiver &rx,
                                    const std::vector<double> &frequenciesHz,
                                    int maxInternalReflections = 0, bool matchedPort = true) const;

    private:
        Rectangle front_;
        std::vector<Layer> layers_;
        Material background_;
        double thickness_ = 0;
    };
} // namespace rt::layers
