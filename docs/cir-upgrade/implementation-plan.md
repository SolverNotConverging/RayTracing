# Implementation plan for communications and radar CIRs

> This is the original design and acceptance plan. The [implementation report](validation.md) maps the milestones to the delivered APIs, tests and remaining research. The [current examples](../../examples) use the actual interfaces.

[Repository review and measurements](README.md) · [Reproduce the baseline](reproduce.py)

**First release goal** — a static, reciprocal, polarized link with reliable planar paths, calibrated amplitude and phase, and a sampled impulse response over an explicit frequency band. **Second goal** — a physically validated contribution from a straight conducting edge, through-wall propagation and a calibrated radar echo. Use the CPU implementation as the reference for optional CUDA.

I assume far-field antenna patterns, SI units and the existing negative-time phasor convention. I use 10 and 77 GHz for regression continuity. Frequency band, geometry scale, runtime budget, antenna reference plane and acceptable measurement error remain application inputs. Preserve analytic primitives and the Gaussian API. A mesh importer, moving arrays and GPU acceleration can arrive incrementally.

## Delivery order

Each row is a reviewable milestone. The estimates are rough single-engineer effort for the stated first version, including tests. They exclude acquisition of measurements, external solver runs and later research extensions. Start the independent work in parallel where possible.

| Milestone | Depends on | Main change | Exit test | Effort |
| --- | --- | --- | --- | --- |
| M0 | Current tree | Reproducible tests, performance counters and safe APIs | Existing suites pass from clean builds. New failures are isolated and tracked. | 1–2 weeks |
| M1 | M0 | Correct interfaces, material identity and antenna normalization | Oblique slab, magnetic transmission and aperture tests below pass. | 2–4 weeks |
| M2 | M0 | Physical patches, deterministic specular search and CPU scene queries | All 19,440 wall cases, seam invariance and geometric reciprocity pass. | 3–5 weeks |
| M3 | M1, M2 | Port calibration, frequency sweep, sampled CIR and communications metrics | Friis, two-ray cancellation, fractional delays and fresh-solve parity pass. | 3–5 weeks |
| M4 | M2, M3 | First-order polarized PEC diffraction | Independent half-plane and wedge comparisons pass across boundaries. | 4–8 weeks |
| M5 | M1–M3 | Finite-thickness, parallel dielectric layers | Slab echo spacing, complex transmission, refraction and loss agree with references. | 3–6 weeks |
| M6 | M3 | Calibrated single-scatterer radar and waveform processing | Mono/bistatic range, complex echo, power scaling and matched-filter tests pass. | 3–5 weeks |
| M7 | M0 onward | CPU batching and profiling, then optional CUDA pilot after M3 | Correctness, reproducibility, memory and end-to-end timing gates pass. | 2–4 weeks CPU, 3–6 weeks GPU pilot |

M4, M5 and M6 can proceed independently after M3. Validate each interaction in isolation before enabling reflected–diffracted, penetrated or target-mediated multipath. Include the corresponding plots and examples in each milestone.

### Where to put the changes

Keep the two existing `solve` entry points as façades. Add modules only when their first test and use case land.

| Proposed location | Responsibility |
| --- | --- |
| `include/raytracing/scene.hpp`, `src/scene.cpp`, `src/bvh.cpp` | Compile the existing scene descriptions into patches, edges and shared query data. Keep analytic intersections in `geometry.cpp`. |
| `src/images.cpp`, `src/diffraction.cpp`, `src/layers.cpp` | Generate and verify typed interactions. Use a separate field evaluator for each interaction law. Keep the existing sampled and curved search available. |
| `include/raytracing/channel.hpp`, `src/channel.cpp`, `src/radar.cpp` | Own path records, port normalization, frequency sweeps and target scattering. Keep the current carrier tap operations in `field.cpp`. |
| `python/bindings/channel.cpp`, `python/raytracing/channel.py`, `radar.py` | Expose batched arrays and metadata. Start sampled transforms, metrics and waveform processing in NumPy with explicit axes. |
| `tests/cpp`, `tests/python`, `benchmarks` | Pair every interaction with a native analytic case, a public API regression and a convergence or performance sweep. |

If the existing pipe example in [the cylinder test](../../tests/cpp/test_cylinder_return.cpp) is the main radar use case, schedule a separate rim and focusing study alongside M4. Straight-edge UTD alone cannot recover the excluded on-axis family.

## M0 · Protect the baseline and fix result consistency

1. **Separate test output from references.** In `tests/cpp/CMakeLists.txt` write spreading data below `CMAKE_CURRENT_BINARY_DIR`. Make archive refresh explicit. Run CTest, install and consume the native package, build a clean wheel, then run pytest from outside the source package. Have separate minimal and headless visualization jobs. Print the commit, binary path and hash, platform, dependencies and configuration in every run. Use a single version source where practical.
2. **Turn the audit into assertions.** Port the small cases from [reproduce.py](reproduce.py) to native tests and public API tests. Run the full geometry sweep on a scheduled or release job and keep a handful of angles and ranges in normal CI. Track each known failure with a narrowly scoped expected failure until its fix lands. Keep the cylinder, mirror, slab, beamlet and caustic checks.
3. **Make updates transactional.** Validate antenna patterns, frequencies, power references, finite calibration and all path projections before updating a receiver. Share delay-grouping validation across both solvers. Preserve unit-analyzer semantics. Return read-only result snapshots. Add a separate `with_receiver(...)` API and keep the old setter as a compatibility wrapper.
4. **Expose failure reasons.** Count launched rays, receptions, candidate sequences, converged paths, duplicate paths, missing fields by status and grouped taps separately. A trace status of “received” currently only guarantees a sphere intersection. Include solver settings, stopping limits and excluded contributions in the result. Fix the empty stem plot and plane-wave preview here.

## M1 · Correct and cache the electromagnetic calculations

- In `material.cpp` and `beam.cpp` use consistent incident and outgoing wavevectors and impedances. Carry tangential wavevector information through lossy planar interfaces. Document the approximation used by curved weak-loss beams. Flag unsupported cases explicitly. Test TE and TM in both directions, zero and small loss, Brewster incidence, grazing limits, total internal reflection and unequal permeability. Require continuous fields as loss tends to zero away from critical angles.
- Define electromagnetic equivalence independently from a material's display name. For coincident boundaries retain distinct region identities and documented precedence. Preserve a transparent crossing between identical media. Validate overlapping sheets before tracing.
- In `antenna.cpp` adapt power integration to electrical size, exploit wire symmetry and check convergence by increasing angular resolution. Cache per immutable model, excitation, power convention, medium and frequency. Check angular and frequency coverage of imported patterns before a sweep. Test CST/HFSS phase sign, wrap, poles, interpolation, rotations and mismatched grids. Store the declared phase centre and avoid shifting both the geometry and pattern phase for the same offset.
- **Suggested numerical gates** — For normal magnetic transmission require both field coefficients to agree with 4/3 within 10⁻¹². For the 30° TE test at `εr = 4 + 10⁻¹⁰ i` require the field to converge to the lossless result within 10⁻⁷ at matched depth. Compare the full complex lossy slab to a transfer matrix as depth increases. Target <0.1% relative error for the stated weak-loss planar case. Require <0.01 dB error against converged antenna power integrals, including the 75λ case.

## M2 · Compile geometry and find paths reliably

Introduce a read-only `CompiledScene` shared by point and beam query code. Retain separate rules for reflecting sheets and bounded volumes. Add a new `PathGeometry` record with ordered vertices, segment directions and lengths, medium IDs, interaction types, physical patch or edge IDs, underlying primitive IDs, local polarization frames, visibility status and error diagnostics. Keep carrier fields and tap grouping out of that record.

1. Build adjacency from analytic faces and welded triangle boundaries. Merge only contiguous, coplanar, electromagnetically equivalent faces. Preserve openings, material seams and real corner angles. Classify free edges, two-face wedges, curved rims and nonmanifold cases. Reject or diagnose inconsistent topology. Test invariance to triangulation, winding where two-sided, insertion order and rigid transforms.
2. Implement `closest_hit`, `occluded` and tie-aware hit queries over a bounding volume hierarchy (BVH). Keep a brute-force backend for small scenes and differential tests. Use the same tolerances in discovery, refinement, spreading and segment visibility. Preserve coincident hits within the tolerance of the actual nearest distance. Suppress self-hits only at the intended endpoint. Include nearby thin blockers and touching regions in the test set.
3. Always check line of sight for distinct endpoints. Reflect the source across each planar patch, intersect the image-to-receiver line with the actual finite patch, and verify both legs. Include a colocated Tx/Rx case with no zero-length direct contribution. Use the unfolded length for smooth planar spreading. For higher orders enumerate up to an explicit budget, prune infeasible sequences, then combine with sampled discovery. Report explored depth and cutoffs.
4. Keep Newton shooting for curved paths. Seed adaptively near visible reflectors, previous receiver positions and missed capture regions. Retain multiple stationary solutions for one sequence. Bucket by interaction identity, then compare vertices, lengths and directions with tolerances. Distinct equal-delay paths must survive until coherent summation. Compare the new Jacobian with the existing finite-difference estimator and keep receiver caustics explicit.
5. **Acceptance** — Require all wall echoes at `2R/c` within 0.1 ps and the complex PEC image solution within 10⁻⁶ relative error, including a split face. Verify that swapping endpoints reverses vertices and directions while preserving path lengths and visibility. Check occluded images and two-bounce images. For curved cases track path recall and the complex response as angular density and capture radius vary. Do not claim exhaustive coverage for budgeted higher orders.

The [Sionna RT technical report](https://arxiv.org/abs/2504.21719) describes a useful hybrid of sampled discovery, image geometry and deduplication. Here the one-bounce planar search should be independent of whether a sampled ray approaches the receiver.

## M3 · Define calibrated wideband channels

### Output contracts

| Product | Definition and units | Compatibility |
| --- | --- | --- |
| Carrier taps | Existing point coefficient or projected beam field at the carrier, with geometric or launch-relative delays in seconds | Keep `solve`, `impulse_response` and `frequency_response(offset_hz)`. Document frozen coefficients and grouping. |
| Frequency response | Complex field in V/m or dimensionless matched-port transfer `H(f)` on absolute positive frequencies in Hz | Require an explicit output kind and source, load, polarization and reference-plane metadata. |
| Sampled response | Complex baseband samples, declared time origin, normalization and applied window or filters | Retain the original spectral samples and the unmerged path contributions when requested. |
| Radar echo | Target-mediated port response, optionally convolved with a specified waveform and receiver filter | Separate target echo, direct leakage, background multipath, raw received signal and matched-filter output. |

**Proposed API sketch.** The names below describe new interfaces. They are not available in 1.0.1.

```python
compiled = rt.compile_scene(scene, backend="cpu")
paths = compiled.find_paths(tx.position, rx.position, max_reflections=2, max_diffractions=0)
channel = rt.evaluate(paths, tx, rx, frequencies_hz=f, output="matched_port")
cir = channel.to_cir(reference_hz=fc, time_origin_s=0, window="hann")
profile = cir.power_delay_profile()
```

Expose equivalent C++ operations. Keep `max_diffractions=0` until M4 is enabled. Define array axes explicitly, for example `[snapshot, rx_port, tx_port, frequency]`. Stream blocks of links and tones for large jobs. A geometry cache is valid only while the scene, positions and propagation law preserve the ray trajectories. Retrace or revalidate when refraction, motion, critical angles or visibility change. Start with fresh solves per tone as the reference, including relaunch of Gaussian beams.

### Port calibration and phase

- Check whether each antenna's first or last interaction is in the far field. For a largest aperture dimension of 0.10 m at 77 GHz the [usual 2D²/λ estimate](https://www.itu.int/dms_pubrec/itu-r/rec/bs/R-REC-BS.1698-1-202305-I%21%21PDF-E.pdf#page=8) is about 5.1 m. Treat this as a warning threshold. At shorter distances allow calibrated near-field or aperture data and validate against a reference.
- Use explicit peak or RMS conventions, impedance, accepted or radiated power, receiver match, pattern phase reference and any cable delay. Apply antenna gain and polarization once. For a matched link, `|H|² = P_available,Rx / P_accepted,Tx`. In free space with aligned lossless isotropic ports require `|H| = λ/(4πR)` and propagation phase `+2πfR/c` for the chosen references. Extend to measured ports only with documented mismatch and calibration. See [Friis](https://capmimo.ece.wisc.edu/capmimo_papers/friis_original_1946.pdf).
- Evaluate each path at each frequency before grouping. For a nondispersive ray write `Hₚ(f) = Aₚ(f) exp(+i2πfτₚ)`, where `Aₚ` excludes propagation phase. An existing carrier tap already contains that phase. Multiply it only by the **offset** phase for the frozen approximation. For a dispersive path accumulate complex propagation once, with consistent attenuation and frequency-dependent interface, antenna and diffraction terms.
- Keep geometric delay, phase optical length and group delay distinct. Under this convention group delay is `+d arg H / (2π df)` on a continuous phase branch. Mask deep nulls. Track the beam waist, launch plane and imported pattern phase origins. Do not infer independent propagation delays for numerical beamlets from their launch phases.

### Sampling and metrics

For `N` uniformly spaced baseband offsets in increasing, centred order, use `Δt = 1/(N Δf)` and a periodic delay span of `1/Δf`. Check that expected delays plus pulse support fit the selected span after referencing. With this project's positive propagation phase, transform into delay with the **negative** exponent. For a real window `w` and unit peak for an on-bin, flat-amplitude path, use the following [NumPy DFT convention](https://numpy.org/doc/1.26/reference/routines.fft.html).

```python
# nu = (np.arange(N) - N//2) * df, H[k] evaluated at fc + nu[k]
spectrum = w * H * np.exp(-2j * np.pi * nu * time_origin_s)
h = np.fft.fft(np.fft.ifftshift(spectrum)) / w.sum()
delay_s = time_origin_s + np.arange(N) / (N * df)
```

This is a unit-peak response for displaying arrivals. Supply separate scaling for energy, continuous inverse-transform units and waveform convolution. A nonuniform sweep needs direct quadrature or validated resampling. Zero padding interpolates the displayed response. Physical separation of close arrivals depends on measured bandwidth, weighting and waveform. For 1,024 tones spaced by 1 MHz, the period is 1 μs and the sample spacing is 0.9765625 ns.

- Sum unresolved complex contributions before taking power. Label a single realization's `|h|²` separately from an averaged power delay profile. Report absolute and excess delay, received power, mean delay, RMS spread, angle of departure/arrival, polarization and coherence bandwidth with declared averaging, thresholds and noise floor. Keep weak paths until their contribution to error has been bounded.
- **Acceptance** — Test odd and even grids, one on-bin delay, fractional delay against direct summation, a shifted reference, equal-delay cancellation, two-ray nulls, wraparound and an empty channel. Require agreement with fresh solves across the band and test antenna reciprocity with consistent port bases. Use both relative complex error and absolute error referenced to a nonzero peak near nulls.

## M4 · Implement polarized edge diffraction

Start with one diffraction at a straight edge of a perfectly conducting (PEC) half-plane or convex wedge in a homogeneous, lossless medium. Use the [Kouyoumjian–Pathak uniform theory of diffraction (UTD)](https://ntrs.nasa.gov/citations/19750029381) with the project's phasor sign. This scope supports a meaningful shadow test while keeping a single independently verifiable physical model.

1. **Topology.** Store edge endpoints, tangent, oriented adjacent normals, exterior wedge angle, face IDs and boundary type. Recognize a thin screen explicitly. Exclude internal triangulation seams. Flag unsupported material junctions, nonmanifold edges, smooth silhouettes and curved rims.
2. **Discovery.** Enumerate potentially visible edges even when no specular path reaches the receiver. For `D(s) = A + s t` with unit edge tangent `t`, solve `t · (u_in − u_out) = 0`, where `u_in` points Tx→D and `u_out` points D→Rx. This is stationarity of the broken path length. Bracket the root on the finite interval, check the exterior sector and verify both legs. Reject out-of-interval roots. Diagnose edge-parallel incidence and degenerate stationary points.
3. **Fields.** At each frequency transport the incident field into the edge basis, apply the soft/hard dyadic coefficients, UTD transition functions and diffraction spreading, then rotate into the outgoing basis. Count propagation phase and incident spreading once. The specular receiver-plane determinant cannot supply the edge spreading law. Use stable limiting expressions at shadow and reflection boundaries. Compute the total coherent direct, reflected and diffracted field using consistent boundary ownership.
4. **Validation.** Check the plane-wave limit against an independent Sommerfeld half-plane solution. Test finite point-source distances separately against converged 3D half-plane and wedge references for both polarizations and oblique incidence. Start with many wavelengths on both legs and stationary points well away from endpoints. Sweep the receiver through lit, shadow and reflection transitions, with rotation, source/receiver exchange and frequency sweeps. Check finite total fields, continuity under step halving, complex phase and disappearance of artificial seams. [ITU-R P.526, section 4.1](https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.526-16-202511-I%21%21PDF-E.pdf#page=22) provides an additional scalar knife-edge check. Its loss curve cannot certify a polarized complex wedge response.
5. **Extension.** After single-edge validation, add reflection–diffraction and diffraction–reflection by unfolding planar legs and rechecking visibility. Treat endpoint scattering, multiple diffraction, dielectric wedges, circular rims, creeping waves and receiver caustics as separate models. A finite edge using a local infinite-wedge coefficient needs a validity warning near its ends. For the centred cylinder case, compare a finite receive aperture or uniform caustic treatment against a full-wave reference before assigning finite returns.

**Proposed first gate** — Predeclare the high-frequency test geometries, field reference and illuminated and shadow regions. Aim for ≤1 dB magnitude and ≤10° phase error on samples above −40 dB of the reference peak. Report weaker samples as absolute complex errors relative to the reference peak. Inspect the residual on both sides of each transition as the angular step halves. Report the supported distance and angular domain even when tests pass.

## M5 · Propagate through bounded materials

Introduce a layer stack and region traversal for point paths, keeping the existing reflecting half-space semantics intact. Start with homogeneous, plane-parallel layers. Solve the refracted path between finite endpoints, enforce Snell's law, test lateral displacement and clipping, and include transmission Jacobians. Evaluate complex permittivity, conductivity and permeability on the requested band. Declare model validity and forbid silent extrapolation. Add measured dispersion tables or fitted passive material models when data exists.

Use either explicit internal paths or a coherent stack operator for a given interaction. Using both counts echoes twice. Check the plane-wave limit against an independent transfer matrix and the existing beam solution. At normal incidence in a nondispersive slab, adjacent internal round trips must differ by `2nd/c`. Compare phase, attenuation, passivity and truncation as thickness, angle and loss change. Extend to general penetrable volumes after testing region entry, exit, total internal reflection and overlapping objects.

For rough surfaces, first measure the residual after deterministic specular, transmission and diffraction paths. Add a calibrated scattering law only where supported by data. Budget the power removed from the coherent term, preserve polarization and use reproducible samples with spatial continuity. Compare the late delay tail, angular spread and integrated power on held-out scenes.

## M6 · Add a radar scattering and waveform layer

A PEC plane in geometric optics and a compact radar scatterer have different range laws. Keep both benchmarks.

- Start with one point scatterer between two visible legs. Store a complex polarimetric scattering amplitude in metres with input and output bases, aspect, frequency and phase centre. Under the convention `E_s/E_i = S exp(+ikR)/R` for a selected polarization, `σ = 4π|S|²`. A scalar radar cross section (RCS) supplies power only. Require a phase model or label a power-only prediction. Do not silently add a target representation on top of the same object's explicit reflecting geometry.
- For matched co-polarized ports in free space, check `τ = (Rₜ + Rᵣ)/c` and `Pᵣ/Pₜ = Gₜ Gᵣ λ² σ / [(4π)³ Rₜ² Rᵣ²]` against the [radar equation](https://www.mathworks.com/help/radar/ref/radareqsnr.html). In the monostatic case doubling range gives twice the delay and 1/16 the power for fixed RCS. Validate several bistatic geometries and cross-polarization channels. Reserve `cτ/2` for a monostatic free-space equivalent range. A bistatic delay identifies a path sum.
- Add independent Tx and Rx responses, reference delay, coupling or leakage input, and background subtraction in complex units. For pulses use linear convolution and a [matched filter](https://www.mathworks.com/help/signal/ug/radar-pulse-compression.html) with the known filter lag removed. For frequency-modulated continuous-wave (FMCW) radar, model the actual chirp, dechirp convention and sampling. Keep these outputs distinct from the propagation impulse response. Test sub-bin delay, two resolvable targets, sidelobes and waveform energy.
- Next add trajectories and coherent snapshots. Track stable path IDs through motion and update phase from changing path length. Check the signed complex phase rate for approaching and receding links before labelling Doppler. Avoid double application of motion phase. Add exact multiple-input multiple-output (MIMO) element paths before validating a far-field array approximation.
- For extended objects compare a conducting sphere against a converged sphere solution and a finite plate against an independent solver or measurement. Introduce physical-optics surface integration with a documented edge correction and explicit ownership of overlapping contributions. Keep near-field apertures, clipping and cavity resonances outside validated claims until separately tested.

## M7 · Accelerate only verified work

| Step | Implementation | Decision gate |
| --- | --- | --- |
| Instrument | Record build, traversal, discovery, refinement, spreading, antenna, frequency evaluation, synthesis and transfer times. Count intersection queries, candidates, discarded paths, memory and frequency samples. | Repeated warm and cold runs on the same scenes. Preserve both a small interactive case and a large batch. |
| CPU | Reuse compiled scenes, normalization and buffers. Batch receiver positions and tones. Parallelize independent work with thread-local candidates and stable reductions. Offer a serial reference. Replace per-segment history copies with parent indices. | Compare path identities, statuses, complex fields and grouped samples across thread counts. Measure time per link and peak memory. |
| CUDA pilot | Add opt-in `RAYTRACING_ENABLE_CUDA` and `cpu / cuda / auto` selection. Start with tiled path-by-frequency evaluation and coherent reduction. Consider batched visibility and launch traversal only if profiling warrants it. Keep difficult roots, tie handling and near-critical cases on the CPU initially. | Include uploads, downloads, synchronization, compilation and initialization separately. Retain a CPU-only install and report unsupported features or fallback. |
| Scale | Use contiguous arrays, persistent scene buffers, compact work queues and bounded chunks. Avoid a dense paths × frequencies × links temporary. Consider OptiX or another accelerator only behind the query interface. | Promote a GPU backend after a repeatable end-to-end gain, initially targeting at least 2× over optimized CPU on the designated large batch with equal accuracy. |

The review machine exposes an RTX 4070 Laptop GPU with roughly 8 GiB. Treat this as a pilot platform. The [CUDA performance guide](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/) explains why transfer costs matter. Start in double precision for coordinates, path length, phase and coherent reduction. At 77 GHz, 1° corresponds to about 10.8 μm of total path length in free space. If lower precision is tried for traversal, recheck uncertain hits and preserve the phase budget.

Benchmark a single link, the existing cylinder, an indoor multi-wall scene and a batch of at least 128 receivers × 1,024 tones. Sweep primitive count, bounce limit and edge density independently. Compare against a serial double-precision reference with identical physics. An initial numerical gate is identical event sequences for deterministic fixtures, relative complex spectrum error below 10⁻⁶ and phase error below 0.1° for terms above −40 dB relative to peak. At nulls use absolute error scaled by the reference peak. These are proposed implementation thresholds, independent of physical model error.

## Visualization and release evidence

| User task | Plot or export | Test |
| --- | --- | --- |
| Explain a missing echo | Link a sortable path table to 3D geometry and tap IDs. Colour by interaction, delay, level or failure reason. Show wedges, blockers, mesh seams and rejected paths on demand. | A split wall is one reflector. A blocked link reports its blocker. A caustic is labelled explicitly. |
| Evaluate a communication link | Show complex `H(f)`, phase, group delay, unmerged paths, band-limited CIR and averaged power delay profile. Declare units, averaging, dB reference, time origin and bandwidth. | A two-ray notch, a fractional arrival and a merged pair remain distinguishable. |
| Interpret radar | Plot raw echo, matched-filter magnitude, equivalent monostatic range or bistatic delay and a range–Doppler map when snapshots exist. | Plot markers agree with predicted delay, phase rate and compensated filter lag. |
| Evaluate beams and performance | Show beam footprints relative to boundaries, field sections, clipping warnings, power by termination and time by stage. Batch 3D line cells by interaction type. | Off-screen tests inspect plotted values, labels and finite bounds. Handle empty, all-zero and all-invalid data. |

Export arrays and a versioned metadata manifest with axes, units, phase convention, reference planes, configuration, scene hash, solver revision, backend, tolerances, seeds and path provenance. Use paired C++ and Python examples that produce the same reference values.

**Final acceptance needs independent data.** Start with a free-space link, a wall, a screen shadow sweep, a slab and a calibrated radar reflector. Compare simulation and complex measured or full-wave sweeps at the same reference planes, poses, frequency grid and window. Calibrate gain and delay once on a reference fixture, then hold out positions, angles and materials. Do not fit an arbitrary complex scale or time shift separately to each test. Report complex spectral error, first-arrival error, path power, delay spread, missed echoes, radar range bias and sidelobes with uncertainty. See [NIST’s controlled-channel comparison](https://www.nist.gov/publications/millimeter-wave-channel-sounder-performance-verification-using-vector-network-analyzer). Set physical tolerances from instrument uncertainty and application needs.

**First three pull requests** — isolate the test outputs and capture the failures, repair the interface physics with independent slab tests, then add deterministic one-bounce reflections with coplanar patch support. The third can proceed alongside the second once the new regression fixtures are in place.
