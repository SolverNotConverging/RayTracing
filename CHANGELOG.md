# Changelog

## 1.1.0 — 2026-12-12

- Added reusable compiled scenes, BVH traversal, physical planar patches, deterministic finite image paths, polarized diffraction and optional mixed reflection and edge paths.
- Corrected lossy interfaces, magnetic transmission, material equivalence, receive normalization and receiver updates. Conflicting coplanar materials now raise an error.
- Added calibrated field and matched-port spectra, sampled CIRs, communications metrics, explicit parallel-layer paths, scattering targets, waveform processing, coherent motion and array sweeps.
- Added CPU threading, optional CUDA phase synthesis and reduction, result archives, channel and beam views, and numerical and performance checks.
- The Python package distinguishes carrier solves from calibrated spectra. Diffraction paths expose their edge geometry and return `None` for specular refinement and spreading. See the [implementation report](docs/cir-upgrade/validation.md) for limits.

## 1.0.1 — 2026-10-16

Restore public-entry numerical option checks lost during cleanup: refinement/backtracking/halving limits, finite steps and tolerances, singular-value cutoffs, deduplication bounds, finite delay grouping, and the supported weak-loss ratio. Valid-input numerical formulas remain unchanged.

Restore independent point-ray spreading/caustic and Gaussian-beam analytical benchmarks, integrate them into CTest/pytest, and allow beam numerical checks without visualization packages.

Validation: 11 CTest targets and 35 numerical Python tests pass; 2,716 point analytical/diagnostic checks and 23 beam analytical/convergence checks pass. All 1,340 pre-cleanup/current spreading, caustic, and convergence CSV rows match exactly. Seventeen regression cases reproduced the missing guards before repair.
