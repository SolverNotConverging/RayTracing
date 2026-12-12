#pragma once
#include "antenna.hpp"
#include "diffraction.hpp"
#include "field.hpp"
#include "scene.hpp"
#include "tracing.hpp"

// Point-source multipath solver: discover reflection sequences with coarse
// rays, refine exact specular paths, then rebuild coherent receiver fields.
namespace rt {
    struct Transmitter {
        Vec3 position = Vec3::Zero();
        Antenna antenna;
    };

    struct Receiver {
        Vec3 position = Vec3::Zero();
        Antenna antenna;
    };

    struct SolverConfig {
        double frequencyHz = 77e9;
        std::size_t rayCount = 2000;
        int maxReflections = 8;
        double maxDistance = 20.0;
        double receptionRadius = 0.12;
        double sourceReference = 1.0;
        double delayTolerance = 1e-13; // seconds
        Material background;
        RefinementOptions refinement;
        SpreadingOptions spreading;
        DeduplicationOptions deduplication;
        int maxImageOrder = 2; // capped at maxReflections, minimum 1
        std::size_t imageBudget = 10000; // extra trials at order >= 2
        int maxDiffractions = 0; // 0 or 1
        bool mixedDiffraction = false; // also one planar reflection before or after an edge
    };

    struct Candidate {
        RefinementResult refinement;
        std::vector<Vec3> coarseVertices;
    };

    struct Path {
        std::size_t candidate = 0;
        RefinementResult refinement;
        SpreadingResult spreading;
        std::optional<PathField> field; // absent when spreading is singular
        Vec3C sourceField = Vec3C::Zero();
        Complex coefficient = 0.0; // receive-antenna response
        std::optional<DiffractionPath> diffraction;

        std::vector<Vec3> vertices() const; // Tx, reflections, Rx
    };

    struct SolverDiagnostics {
        std::size_t launchedRays = 0, receptions = 0; // sampled rays and sphere crossings
        std::size_t imageTrials = 0; // excludes direct path and sampled fallback
        int imageOrder = 0; // highest order attempted, possibly incomplete
        bool imageBudgetExhausted = false;
        std::size_t candidateCount = 0, convergedCount = 0, duplicateCount = 0;
        std::size_t fieldCount = 0, tapCount = 0;
        // Counts by enum ordinal, over retained candidates and unique specular paths.
        std::vector<std::size_t> refinementStatusCounts =
            std::vector<std::size_t>(static_cast<std::size_t>(RefinementStatus::UnresolvedEdge) + 1);
        std::vector<std::size_t> spreadingStatusCounts =
            std::vector<std::size_t>(static_cast<std::size_t>(SpreadingStatus::Caustic) + 1);
    };

    struct SimulationResult {
        SolverConfig config;
        Scene scene;
        Transmitter transmitter;
        Receiver receiver;
        std::vector<Path> paths;
        // Discovery trials; converged planar sequences keep one representative.
        std::vector<Candidate> candidates;
        ImpulseResponse impulseResponse; // tap.paths index into paths
        std::vector<std::size_t> traceStatusCounts = std::vector<std::size_t>(traceStatusCount, 0);
        SolverDiagnostics diagnostics;
        std::vector<std::string> warnings;
    };

    SimulationResult solve(const Scene &scene, const Transmitter &tx, const Receiver &rx,
                           const SolverConfig &config = {});
    SimulationResult solve_compiled(const CompiledScene &scene, const Transmitter &tx, const Receiver &rx,
                                    const SolverConfig &config = {});

    // Reapply a receive antenna to the stored incident fields without retracing.
    void set_receiver_antenna(SimulationResult &result, const Antenna &antenna);
    SimulationResult with_receiver(const SimulationResult &result, const Antenna &antenna);
} // namespace rt
