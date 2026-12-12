#pragma once
#include <raytracing/solver.hpp>

namespace rt::detail {
    void discover(SimulationResult &result, const CompiledScene &scene, const RefinementOptions &refinement);
    std::vector<std::size_t> unique_candidates(const std::vector<Candidate> &candidates,
                                               const DeduplicationOptions &options);
} // namespace rt::detail
