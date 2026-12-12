# CIR solver review

> **Historical baseline.** The findings and line numbers below describe the original checkout. See the [implementation and validation report](validation.md) for the upgraded solver, limits and measured performance.

**Review of `dd99544` · RayTracing 1.0.1 · 12 December 2026**

[Implementation plan](implementation-plan.md) · [Reproduction script](reproduce.py) · [Existing numerical benchmarks](../../benchmarks/README.md)

**Keep the C++ field and beam kernels. Fix path discovery and interface physics first.** A valid wall echo disappeared when I rotated the geometry, swapped link endpoints or split a face into triangles. An oblique dielectric slab amplified a unit plane wave by more than a million in the weak-loss limit. These failures affect different solvers. More launch rays cannot address both.

The next milestone should produce a calibrated complex transfer function over frequency, with a traceable contribution from each path. That gives communications and radar a common foundation for diffraction, finite-bandwidth sampling and comparison with measurements. A radar target needs a separate scattering model.

## What passed

I reviewed the public C++ headers, implementations, Python bindings and package, examples, tests, build files, benchmark generators and retained audit results. I built the native library and Python extension from this checkout in Release mode on Windows x64 with MSVC 19.51, CMake 4.2.3, Python 3.14.5 and NumPy 2.5.4.

| Fresh run | Result | What it establishes |
| --- | --- | --- |
| Native tests and examples | 10/10 through CTest, plus the spreading executable run separately | All 11 targets passed. Running spreading separately kept its CSVs in the build tree. |
| Point-ray spreading | 2,716 checks, maximum relative error 1.85075 × 10⁻⁶ | Good agreement with analytic spreading and focus counts for the supplied paths. |
| Python | 37/37, including both off-screen viewer tests | Existing API cases work. The suite includes the 23 beam reference checks. |

Preserve the SI and `exp(−iωt)` conventions, vector polarization, nearest-hit replay, refined receiver locations, internal caustic phase, branch accounting and analytical references. Keep both solvers. The beam solver has useful finite-waist and dielectric physics. The point solver handles point-to-point links and already supports colocated endpoints. The [cylinder regression](../../tests/cpp/test_cylinder_return.cpp#L65-L104) is especially valuable for radar.

## 1. Missing and inconsistent paths

![Wall echo recovery versus one-way distance, measured for 360 rotations at each of three launch counts](wall-coverage.png)

One 6 m × 6 m perfectly conducting (PEC) rectangle faces colocated isotropic ports at the origin. Its centre lies on the surface normal through the ports. Rotate about the vertical axis in 1° steps at each of 18 distances, allow one reflection and keep the other defaults. Every geometry has a specular path through the centre, length `2R`. The chart counts exactly one tap within 0.1 ps of `2R/c`. This measures discovery and field availability in this family of scenes, independent of any finite-plate scattering approximation.

| One-way range | 2,000 launches | 8,000 launches | 20,000 launches | Required by geometry |
| --- | ---: | ---: | ---: | ---: |
| 1 m | 360 | 360 | 360 | 360 |
| 5 m | 22 | 108 | 256 | 360 |
| 9.5 m | 10 | 23 | 66 | 360 |

**P0 · Discovery depends on a capture sphere.** [solver.cpp, lines 96–124](../../src/solver.cpp#L96-L124) explicitly seeds the direct ray. Reflections reach refinement only after a sampled ray intersects the receiver sphere in [tracing.cpp](../../src/tracing.cpp#L41-L56). Its angular size falls with unfolded path length. For a 5 m wall, the half-angle is only `asin(0.12/10) ≈ 0.69°`. Even a perfect Newton solver cannot refine a missing candidate.

The same defect affects communications. Using the README wall, identical vertical isotropic ports at `(0,0,0)` and `(1,0.5,0)` and defaults, the forward delays were 3.72936 and 10.14496 ns. The reverse link lost the second tap. Carrier magnitudes were 0.56564 and 0.89443, a **3.98 dB discrepancy**. At 4,000 launches the two directions agreed. Build one-bounce image paths directly and test reciprocity with identical port references.

**P0 · Triangulation changes the CIR.** A 1 m wall returned one tap at 6.67128 ns with magnitude 0.5. Two PEC triangles covering the same square gave a refined path with `INVALID_PERTURBATION` and no tap. [Sequence replay](../../src/sequence.cpp#L32-L46) accepts a hit on the common seam, but [spreading perturbations](../../src/spreading.cpp#L80-L118) cross onto the other primitive. [Deduplication](../../src/refinement.cpp#L44-L62) also keys reflections by primitive. Give connected coplanar faces of the same medium a physical patch ID. Keep distinct edge IDs for real boundaries. Otherwise a new diffraction solver would also create echoes at mesh seams.

**P1 · Material conflicts depend on insertion order.** Two coincident wall sheets with PEC and relative permittivity 4 give magnitudes 0.5 or 0.16667 when added in opposite orders. [Nearest hit](../../src/geometry.cpp#L164-L186) compares normals and distances only. Reject conflicting overlaps or require an explicit precedence rule. Keep the [documented nested-volume ordering](../../include/raytracing/beam.hpp#L38-L40) distinct. Also propagate the configured `tMin` into coarse tracing, which currently uses the default at [tracing.cpp line 48](../../src/tracing.cpp#L48).

## 2. Field accuracy and receive calibration

### P0 · Oblique transmission through a weakly lossy slab

A unit TE plane wave at 10 GHz enters a 20 mm slab in air at 30°. The beam run allows 16 interactions with power pruning disabled. The reference is the infinite parallel-slab series with conserved tangential wavenumber, evaluated independently in [the script](reproduce.py). The finite interaction limit explains a small truncation error in the lossless comparison.

| Relative permittivity | Computed transmitted magnitude | Reference |
| --- | ---: | ---: |
| 4 | 0.75682648 | 0.75682641 |
| 4 + 10⁻¹⁰ i | 1,408,074 | 0.756826 |
| 4 + 0.02 i | 1,011,834 | 0.744516 |

At exit, [fresnel](../../src/material.cpp#L38-L50) reconstructs a complex tangential wavenumber from the incident complex index and a real angle. Enforcing a nonnegative imaginary part of the outgoing normal wavenumber can then reverse its real part. [Beam transport](../../src/beam.cpp#L378-L425) still advances along a forward real Snell direction. The discontinuity as loss approaches zero is decisive. The existing [angle sweep](../../benchmarks/beam_transport.py#L133-L153) uses lossless media and the [lossy slab regression](../../tests/cpp/test_beam.cpp#L35-L51) uses normal incidence.

Preserve the tangential phase and attenuation components for layered media, choose the outgoing solution by the physical boundary conditions and verify normal flux. Give unsupported lossy critical cases a diagnostic. Simply flipping every square root or clipping coefficients could corrupt total internal reflection. [Byrnes discusses branch choices and absorptive media](https://arxiv.org/abs/1603.02720).

### Other reproduced field defects

| Priority | Observation and source | Revision |
| --- | --- | --- |
| P0 | For normal incidence from vacuum into `εr = 1, μr = 4`, [material.cpp line 50](../../src/material.cpp#L50) returns `ts = 4/3` and `tp = 1/3`. The beam code uses both as electric-field multipliers. | With this reflected p basis, use `tp = (η₂/η₁)(1 + rp)`. Both give 4/3. Test rotation of the transverse basis and flux. [Fresnel boundary conditions](https://courses.physics.ucsd.edu/2016/Spring/physics100c/Homework/fresnelequations.pdf) |
| P1 | At 77 GHz a 75λ square, x-polarized aperture yields normalized power 0.181915 with the [fixed quadrature](../../src/antenna.cpp#L240-L268). Independent integration gives 0.997826 on both 512 × 1,024 and 1,024 × 2,048 grids. This biases receive level high by **7.39 dB**. | Resolve lobes according to electrical size, refine to convergence and cache the normalization. The comparison uses the same far-field model and divides power by area/(2η₀) for unit field. |
| P1 | With zero allowed interactions, a vacuum box transmits unit field as `vacuum()`, zero as `dielectric(1)`, and unity again if named “vacuum”. [Default equality](../../include/raytracing/material.hpp#L12-L29) includes the name. [Crossings](../../src/beam.cpp#L145-L160) and [sampling](../../src/beam.cpp#L464-L495) use it. | Separate region identity, electromagnetic equivalence and display names. Verify that renaming a medium never changes branch depth or fields. |

## 3. What the current impulse responses mean

These are limitations of the current models. Preserve the existing results for users who need them.

| Current behavior | Consequence for the upgrade |
| --- | --- |
| [Point fields](../../src/field.cpp#L14-L40) carry carrier phase, Fresnel factors, spreading and a source reference. The [reciprocal antenna](../../src/antenna.cpp#L261-L268) contracts the field bilinearly. The [direct test](../../tests/python/test_point_ray.py#L10-L23) expects magnitude `1/R`. | This quantity depends on excitation and normalization. Add an explicit calibrated port transfer for path loss, insertion loss and radar power budgets. Keep raw V/m accessible. |
| [Beam taps](../../src/beam.cpp#L480-L495) use a Hermitian analyzer and axis optical distance from the launch plane. Their IDs index segments. [Gaussian launch](../../src/beam.cpp#L217-L248) and [aperture sampling](../../src/beam.cpp#L342-L354) can already contain phase. | A tap sum reconstructs a projected carrier field. The axis delay alone misses frequency dependence of the source, off-axis phase, Gouy phase and interfaces. Record time and phase references. Point tap IDs index paths. |
| [Grouping and frequency response](../../src/field.cpp#L44-L73) merge arrivals at the earliest delay and rotate each grouped carrier coefficient by `exp(+i2π Δf τ)`. | The API freezes amplitude and interaction phase. For a fixed-current short dipole, a fresh 11 GHz solve gives 1.10× the magnitude of the 10 GHz result evaluated at +1 GHz. Retain unmerged contributions for wideband work. |
| [Point scenes](../../include/raytracing/solver.hpp#L7-L42) support reflecting surfaces in a homogeneous lossless background. The default 20 m limit is total path length. | A direct monostatic echo beyond 10 m is excluded by configuration. No penetration, edge path, diffuse return, target scattering matrix, moving geometry or antenna array is represented explicitly. |
| [Point reconstruction](../../src/solver.cpp#L130-L145) omits fields for any invalid spreading. [Beam interactions](../../src/beam.cpp#L573-L586) use the axis and warn near edges. | Separate an empty physical channel, failure to find paths, discarded paths and a receiver caustic. The Gaussian envelope already spreads. It does not supply a solution for scattering by an obstacle edge. |

## 4. API, visualization and maintenance

| Priority | Evidence | Change |
| --- | --- | --- |
| P1 | [Receiver update](../../src/solver.cpp#L149-L152) rejects `ShortDipole(-1)` after replacing the stored antenna. The old response survives. [Nested result properties](../../python/bindings/beam.cpp#L150-L159) let a 10 GHz simulation be relabelled 12 GHz with its old segments. | Build projected coefficients and taps in temporaries. Commit together after validation. Expose immutable snapshots or copies, including scene and config. |
| P1 | [Beam grouping](../../src/beam.cpp#L480-L495) accepts NaN and infinite tolerance. Both turn five slab taps into one. [Point options](../../src/solver.cpp#L15-L22) reject them. | Validate finite nonnegative tolerances, finite unit analyzers and finite calibration before any early return. Check mixed frequencies in low-level tap construction. |
| P1 | [Pattern loading](../../src/antenna.cpp#L271-L347) trusts counts and grid order. An HFSS single-sample axis divides by `count − 1`. [Azimuth wrapping](../../src/antenna.cpp#L81-L92) assumes two samples. Equal CST dimensions can hide shifted grids. | Check finite integer sizes and products, monotone axes, coverage, repeated grids, powers and phase convention. Handle or reject singleton axes explicitly. Add malformed and multi-frequency fixtures. |
| P1 | A blocked link with zero reflections raises a zero-size reduction error in [the stem plot](../../python/raytracing/plot.py#L5-L19). [Plane-wave preview](../../python/raytracing/view.py#L108-L128) divides by zero when constructing a finite Gaussian envelope. | Render an empty state with path counts. Draw plane waves as a direction and a labelled reference plane. Assert data, axes and finite coordinates, alongside screenshot tests. |
| P2 | [Bindings](../../python/bindings/point_ray.cpp#L109-L139) omit blocking surface, derivative difference, angular step, area, optical path and transported field. [3D paths](../../python/raytracing/view.py#L65-L83) use relative levels and grey for invalid fields. Colocated endpoint markers overlap. | Expose diagnostics and stable path IDs. Label the dB reference, distinguish zero from invalid and offer a combined Tx/Rx marker. Tie a selected delay to the actual paths. |
| P2 | [README](../../README.md#L50-L54) says one beam tap per segment, although close arrivals merge. Python constructor defaults duplicate C++ defaults. [Gaussian examples](../../examples/cpp/gaussian_beam.cpp) and [Python counterpart](../../examples/python/gaussian_beam.py) show different outputs. | Explain grouping, units, offsets, reference planes and ID types. Generate bindings from native defaults or test equality. Supply matching numerical examples with visualization optional. |
| P2 | [CTest](../../tests/cpp/CMakeLists.txt#L5-L7) writes tracked spreading data. The [historical report](../../benchmarks/report_numerical_audit.py#L8-L21) encodes past counts. No CI workflow is tracked. The local installed wheel reported 1.0.1 yet also exported `Annulus` and `EllipticCylinder`, absent from this revision. | Build into isolated directories. Test a freshly installed wheel and a standalone C++ consumer, with and without visualization. Record revision, binary identity, compiler and run configuration. Refresh versioned baselines explicitly. Keep historical reports separate. |

## 5. CPU measurements and code structure

Release build on this Windows machine, through Python, one warm-up followed by the median of seven batches. These are indicative timings for small synthetic problems. No CUDA kernel exists in the checkout and no GPU speedup was measured.

| Operation | Measured time per call |
| --- | ---: |
| `solve`, 2,000 launches, one allowed reflection, 0 / 16 / 128 / 1,024 spheres | 0.194 / 0.349 / 1.35 / 9.68 ms |
| `Antenna.receive`, isotropic / thin wire / rectangular aperture | 0.00143 / 4.87 / 4.19 ms |

[Receive normalization](../../src/antenna.cpp#L240-L268) recomputes up to 65,536 far-field samples **per accepted path** for a wire or aperture. Cache that scalar first. [Point queries](../../src/geometry.cpp#L164-L186) collect all hits, [beam queries](../../src/beam.cpp#L103-L125) collect and sort, and [beam sampling](../../python/bindings/beam.cpp#L157-L177) loops over points and segments. Python already releases the GIL during the main transport. The remaining work needs native batching and spatial indexing.

Separate scene queries, candidate discovery, path validation, electromagnetic evaluation and response synthesis. Replace repeated candidate copies in [solve](../../src/solver.cpp#L121-L145) and pairwise [deduplication](../../src/refinement.cpp#L178-L196) with indexed records and deterministic buckets. The [variational propagation](../../src/spreading.cpp#L38-L61) used for caustic counting can also supply a Jacobian on smooth paths. Retain finite differences as an independent check near geometry transitions.

## Reproducing the review

Run from the repository root against the intended build. The script prints the loaded native module path and version. It records observations, so a successful exit can include reproduced defects. Only the last command writes a figure. The optional plots require the `viz` extra.

```sh
python docs/cir-upgrade/reproduce.py
python docs/cir-upgrade/reproduce.py --timing --viz
python docs/cir-upgrade/reproduce.py --coverage wall-coverage.png
```

The sweep makes 19,440 solves. Its percentages describe the specified azimuth grid only. No measured channel or full-wave data was supplied for these scenes. The [implementation plan](implementation-plan.md) separates numerical regression thresholds from experiments needed to establish real-world accuracy.
