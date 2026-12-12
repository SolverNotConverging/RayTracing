#include <raytracing/solver.hpp>
#include "images.hpp"
#include "queries.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace rt {
    namespace {
        void require(bool condition, const char *message) {
            if (!condition) throw std::invalid_argument(message);
        }

        bool positive(double x) { return std::isfinite(x) && x > 0; }

        void validate(const SolverConfig &c) {
            require(c.maxImageOrder >= 1 && c.maxDiffractions >= 0 && c.maxDiffractions <= 1,
                    "Image order must be positive and diffraction order must be 0 or 1");
            require(positive(c.frequencyHz) && c.rayCount > 0 && c.maxReflections >= 0 && positive(c.maxDistance) &&
                    positive(c.receptionRadius) && positive(c.sourceReference) &&
                    std::isfinite(c.delayTolerance) && c.delayTolerance >= 0,
                    "Invalid solver frequency, ray count, limits or normalization");
            c.background.validate();
            require(c.background.kind == MaterialKind::Dielectric && c.background.index(c.frequencyHz).imag() == 0,
                    "The point-ray background must be a lossless dielectric");
            const auto &r = c.refinement;
            require(r.maxIterations >= 0 && r.maxBacktracks >= 0 && positive(r.receiverTolerance) &&
                    positive(r.finiteDifferenceStep) && positive(r.maxDirectionStep) &&
                    positive(r.cornerSeparationTolerance) && std::isfinite(r.tMin) && r.tMin >= 0,
                    "Invalid refinement iteration, step or tolerance options");
            const auto &s = c.spreading;
            require(positive(s.angularStep) && s.angularStep <= 0.1 && s.maxStepHalvings >= 0 &&
                    positive(s.relativeDerivativeTolerance) && positive(s.absoluteDerivativeTolerance) &&
                    positive(s.minimumSingularValue) && positive(s.minimumSingularValueRatio) &&
                    s.minimumSingularValueRatio < 1 && positive(s.referenceDistance),
                    "Invalid spreading iteration, step or tolerance options");
            const auto &d = c.deduplication;
            require(positive(d.positionTolerance) && positive(d.angleTolerance) &&
                    d.angleTolerance <= pi && positive(d.lengthTolerance),
                    "Invalid path deduplication tolerances");
        }

        std::vector<std::size_t> sequence_of(const SequenceEvaluation &geometry) {
            std::vector<std::size_t> sequence;
            for (const auto &hit: geometry.reflections) sequence.push_back(hit.surfaceIndex);
            return sequence;
        }

        void make_response(SimulationResult &result, Antenna antenna) {
            const auto &c = result.config;
            antenna.validate(c.frequencyHz, c.background);
            require(positive(antenna.reference_power(c.frequencyHz, c.background)),
                    "Receiver reference power must be positive and finite");
            // Stage every projection before changing the snapshot. Partial
            // pattern coverage can fail on the last arrival.
            std::vector<ImpulseTap> paths;
            std::vector<Complex> coefficients(result.paths.size());
            for (std::size_t i = 0; i < result.paths.size(); ++i) {
                const auto &path = result.paths[i];
                if (!path.field) continue;
                coefficients[i] = antenna.receive(-path.field->arrivalDirection, path.field->normalizedField,
                                                  c.frequencyHz, c.background);
                paths.push_back({path.field->delay, coefficients[i], path.field->normalizedField, {i}});
            }
            const auto count = paths.size();
            auto response = group_taps(std::move(paths), c.frequencyHz, c.delayTolerance);
            for (const auto &tap : response.taps)
                require(std::isfinite(tap.coefficient.real()) && std::isfinite(tap.coefficient.imag()) &&
                        tap.field.allFinite(), "Nonfinite coherent sum");
            result.receiver.antenna = std::move(antenna);
            result.impulseResponse = std::move(response);
            for (std::size_t i = 0; i < result.paths.size(); ++i) result.paths[i].coefficient = coefficients[i];
            result.diagnostics.fieldCount = count;
            result.diagnostics.tapCount = result.impulseResponse.taps.size();
        }
    } // namespace

    std::size_t Scene::add(Surface surface, Material material) {
        validate_surface(surface);
        material.validate();
        surfaces_.push_back(std::move(surface));
        materials_.push_back(std::move(material));
        return surfaces_.size() - 1;
    }

    std::vector<Vec3> Path::vertices() const {
        if (diffraction) {
            std::vector<Vec3> points{diffraction->tx};
            if (diffraction->before) points.push_back(diffraction->before->position);
            points.push_back(diffraction->point);
            if (diffraction->after) points.push_back(diffraction->after->position);
            points.push_back(diffraction->rx);
            return points;
        }
        const auto &geometry = refinement.geometry;
        std::vector<Vec3> points{refinement.transmitterPosition};
        for (const auto &hit: geometry.reflections) points.push_back(hit.position);
        if (geometry.receiver) points.push_back(geometry.receiver->closestPoint);
        return points;
    }

    SimulationResult solve(const Scene &scene, const Transmitter &tx, const Receiver &rx, const SolverConfig &config) {
        return solve_compiled(compile_scene(scene), tx, rx, config);
    }

    SimulationResult solve_compiled(const CompiledScene &compiled, const Transmitter &tx, const Receiver &rx,
                                    const SolverConfig &config) {
        validate(config);
        require(tx.position.allFinite() && rx.position.allFinite(), "Tx and Rx positions must be finite");
        tx.antenna.validate(config.frequencyHz, config.background);
        rx.antenna.validate(config.frequencyHz, config.background);
        const auto &scene = compiled.scene();
        SimulationResult result{config, scene, tx, rx};
        auto refinement = config.refinement;
        refinement.maxPathDistance = config.maxDistance;
        auto spreading = config.spreading;
        spreading.receiverTolerance = refinement.receiverTolerance;
        spreading.tMin = refinement.tMin;
        const auto &surfaces = scene.surfaces();

        detail::discover(result, compiled, refinement);
        auto &stats = result.diagnostics;
        stats.candidateCount = result.candidates.size();
        for (const auto &candidate: result.candidates)
            ++stats.refinementStatusCounts[static_cast<std::size_t>(candidate.refinement.status)];
        stats.convergedCount = stats.refinementStatusCounts[static_cast<std::size_t>(RefinementStatus::Converged)];
        FieldOptions fieldOptions{config.frequencyHz, config.background, config.sourceReference};
        const auto unique = detail::unique_candidates(result.candidates, config.deduplication);
        stats.duplicateCount = stats.convergedCount - unique.size();
        for (auto index: unique) {
            Path path;
            path.candidate = index;
            path.refinement = result.candidates[index].refinement;
            const auto sequence = sequence_of(path.refinement.geometry);
            path.spreading = detail::spread(tx.position, path.refinement.launchDirection, rx.position,
                                            {surfaces, &compiled}, sequence, spreading);
            ++stats.spreadingStatusCounts[static_cast<std::size_t>(path.spreading.status)];
            path.sourceField = tx.antenna.farfield(path.refinement.launchDirection, config.frequencyHz,
                                                   config.background) / spreading.referenceDistance;
            if (path.spreading.status == SpreadingStatus::Valid)
                path.field = reconstruct_field(path.refinement, path.spreading, path.sourceField, scene.materials(),
                                               fieldOptions);
            result.paths.push_back(std::move(path));
        }
        if (config.maxDiffractions) append_diffractions(result, compiled);
        make_response(result, rx.antenna);
        return result;
    }

    void set_receiver_antenna(SimulationResult &result, const Antenna &antenna) {
        make_response(result, antenna);
    }

    SimulationResult with_receiver(const SimulationResult &result, const Antenna &antenna) {
        auto updated = result;
        set_receiver_antenna(updated, antenna);
        return updated;
    }
} // namespace rt
