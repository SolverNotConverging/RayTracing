# Implementation and validation · 1.1.0

The [review](README.md) records defects in `dd99544`. The [plan](implementation-plan.md) describes intended numerical gates. This report distinguishes implemented behavior, checks on this machine and work that still needs independent physical data.

## What changed

| Milestone | Implemented | Evidence |
| --- | --- | --- |
| M0 · Reliability | Snapshot-based results, transactional receiver projection, input checks, path and tap diagnostics, build-local reference output, shared version, native consumer and wheel jobs | [Native tests](../../tests/cpp), [Python tests](../../tests/python), [workflow](../../.github/workflows/validation.yml) |
| M1 · Electromagnetics | Consistent wavevectors and impedances, magnetic transmission, loss continuity, material comparison independent of names, tabulated permittivity, adaptive power integration and caching | [Interfaces](../../tests/python/test_interfaces.py), [antennas](../../tests/cpp/test_antenna.cpp) |
| M2 · Geometry | Immutable BVH snapshot, nearest-hit ties, physical patches, image search, exterior stationary points on spheres and cylinders, sampled higher-order discovery, analytic ray-bundle derivatives and explicit caustics | [Image, visibility and differential tests](../../tests/cpp/test_images.cpp), [cylinder](../../tests/cpp/test_cylinder_return.cpp) |
| M3 · Communications | Frequency-dependent field and port transfer, unmerged path data, FFT and nonuniform transforms, angle and delay metrics, MIMO, streaming and numeric archives | [Channel tests](../../tests/python/test_channel.py), [C++ example](../../examples/cpp/wideband.cpp), [Python example](../../examples/python/wideband.py) |
| M4 · Diffraction | Cached straight-edge topology, finite stationary points, polarized PEC screen and wedge coefficients, optional one-reflection image legs | [Plane-wave comparisons](../../tests/cpp/test_diffraction.cpp), [finite-range comparisons](../../tests/python/test_diffraction.py) |
| M5 · Transmission | Plane-wave stack operator and separate finite stationary paths, internal echoes, Snell refraction, clipping, attenuation and spreading. Gaussian beams share compiled queries and support finite receivers. | [Layers](../../tests/python/test_layers.py), [beam footprint](../../tests/python/test_beam_diagnostics.py) |
| M6 · Radar | Complex 2×2 direct target response, paired reciprocal multipath legs, background, leakage and filter terms, pulse compression, FMCW, snapshots, MIMO and range–Doppler in Python | [Native radar](../../tests/cpp/test_radar.cpp), [radar processing](../../tests/python/test_radar.py), [moving target](../../examples/python/radar_echo.py) |
| M7 · Acceleration | Deterministic CPU tone scheduling, parallel beam sampling, optional double-precision CUDA phase synthesis and coherent reduction | [Benchmark code](../../benchmarks/channel_performance.py), [commands](../../benchmarks/README.md) |

## Numerical checks

Local Release builds used MSVC 19.51, CMake 4.2, CPython 3.14.5 and NumPy 2.5.4 on Windows x64. The CUDA wheel targets compute capability 8.9 using CUDA 13.3. The CPU package has no CUDA dependency. All 17 CTest targets passed in each native build. A separate CMake consumer built all three examples against both installed SDKs. Both extracted wheels passed 143 Python tests each outside the source package, including headless visualization. The hosted CI jobs have not run here.

| Fixture | Baseline | Upgraded result |
| --- | --- | --- |
| PEC wall, 5 m, 360 azimuths, 2,000 launches requested | 22 echoes | 360 echoes. All 19,440 combinations of 18 distances, 360 rotations and three launch counts passed the complex-field and delay checks. |
| Two-ray reciprocal link | Reverse path missing, 3.98 dB discrepancy | Both directions have delays of 3.72936 and 10.14496 ns. Complex responses agree to 10⁻¹⁰ absolute. |
| Triangulated wall | Diagonal return lost | One physical specular path. No extra diffracting edge on the diagonal. |
| 30° TE slab, εᵣ = 4 + 10⁻¹⁰i | Magnitude 1,408,074 | 0.75682648, continuous with the lossless limit |
| 30° TE slab, εᵣ = 4 + 0.02i | Magnitude 1,011,834 | 0.74451620 against 0.74451615 from the independent stack calculation |
| Magnetic interface at normal incidence | TE and TM disagreed | Both transmission coefficients agree with 4/3 within 10⁻¹² |
| 75λ square aperture at 77 GHz | Normalized power 0.181915 | 0.997826, matching the independently refined integral |
| Monostatic constant RCS | No isolated scattering law | A 6 m target gives 6 m from the geometric delay. Doubling range reduces matched power by 16. |

Run `python docs/cir-upgrade/reproduce.py --timing --viz --coverage build/coverage.png` against the built package. The archived wall plot in the review belongs to the baseline. The automated wall sweep uses a smaller capture radius to ensure independence from ray sampling.

### Diffraction

The implementation follows [Kouyoumjian and Pathak](https://ntrs.nasa.gov/citations/19750029381) with the transition function for negative time dependence. A geometric path on the physical boundary is excluded. The shadow-side coefficient supplies half the boundary field. The C++ reference uses an independent angular Bessel expansion of the exterior-sector Green function for a plane wave at `kr=180`. Tests cover both boundary conditions in the lit region, at the shadow and reflection boundaries, and in shadow.

A separate finite-range test integrates the [Biot–Tolstoy scalar wedge response](https://faculty.kfupm.edu.sa/are/djamel/Publications/noise_attenuation_hard_wedge.pdf#page=5) along a deformed contour. It uses radial distances of 1.75 and 1.2 m, axial separation 1.6 m, `k=180 rad/m` and incident azimuth 0.65 rad. It tests six receiver angles including both sides of each transition for exterior angles 270° and 360°. The 128- and 192-point quadratures agree within 10⁻¹² absolute. The largest relative complex error across 24 comparisons is 0.169%. These are scalar soft and hard Green functions. Full vector tests exercise polarization transport, endpoint exchange, mixed paths, visibility and frequency sweeps. A measured polarimetric wedge or full Maxwell simulation would provide additional independent evidence.

### Interpreting the example

![Frequency transfer, phase, group delay and sampled arrivals of a link blocked by a PEC screen](channel.png)

The [example](../../examples/python/wideband.py) uses 256 tones spaced by 4 MHz, a Hann window and a 1,024-point transform. Only the first 25 ns of the periodic record are shown. Dashed lines mark geometric delays. The four screen-edge paths occur in pairs at 6.877 and 7.185 ns and form one early peak. The strongest reflection arrives at 11.478 ns. With a −40 dB gate, the sampled RMS delay spread is 1.639 ns. This number includes the finite-bandwidth pulse shape.

![Interactive path inspector showing the selected screen-edge route and ungrouped delay table](paths.png)

Select a row in `rt.inspect_paths(h)` or use the up and down keys to distinguish equal-delay paths. For the [moving radar example](../../examples/python/radar_echo.py), the geometric range starts at 6 m. The sampled matched-filter peak is at 6.090 m on a 0.234 m range grid and the Doppler peak is +125 Hz. Report the grid and waveform when comparing a peak with a geometric range.

## Performance

See the [benchmark instructions](../../benchmarks/README.md) for reproducible commands. The table gives warm medians on this laptop, including Python calls, memory transfers and synchronization. The CUDA column uses eight CPU threads plus the RTX 4070 Laptop GPU. Full-spectrum calculations still evaluate antenna and interaction laws on the CPU.

| Workload | Serial CPU | 8 CPU threads | CUDA |
| --- | ---: | ---: | ---: |
| 128 receivers × 1,024 tones, six walls, up to two reflections | 1,757 ms | 674 ms | 718 ms |
| 1,024 frozen paths × 1,024 tones | 19.05 ms | 4.96 ms | 0.95 ms |
| 4,096 frozen paths × 4,096 tones | 300.81 ms | 65.53 ms | 7.10 ms |

The 1,024-sphere fixture took 35.58 ms with a linear search and 3.81 ms with the BVH, excluding compilation. The largest absolute complex residual divided by the peak reference magnitude over all recorded backend comparisons was 2.33 × 10⁻¹⁶. This measures numerical agreement with the serial computation.

Full-spectrum CUDA did not meet the proposed 2× end-to-end speedup over threaded CPU. Automatic selection keeps that workload on CPU. Frozen synthesis uses CUDA from one million path–tone products when a device is available. This is an empirical threshold. Re-benchmark for other machines and scene mixes. Use `rt.iter_links(..., tone_block=...)` to bound host memory. A single full response stores all requested path contributions and vector fields.

## Physical scope and remaining validation

- Geometric optics and UTD assume sufficiently high frequency and far-field antenna data. The code warns near an edge endpoint, at short edge legs and inside the estimated far-field distance for supported analytic apertures. A point caustic has no finite field here. Diffraction omits curved rims, vertices, penetrable wedges, repeated edge events and creeping waves. Higher-order and interior curved paths may be incomplete. Motion retraces each snapshot. Branch IDs can swap where several curved roots share a sequence.
- The finite parallel-layer model solves a separate through-link problem with weak loss, a common exterior and no side-wall bounces. Its explicit echoes and the infinite coherent stack are alternative evaluations of the same material. Arbitrarily nested penetrable point-ray scenes, scattering from rough surfaces and a uniform caustic model require further work. Gaussian footprints diagnose potential clipping. The beam solver propagates whole paraxial branches.
- Radar uses one scattering event per target path in vacuum. Targets do not occlude one another. The sphere uses far-field Mie backscatter. The rectangular plate uses a far-field physical-optics integral without edge correction. Both helpers require exact backscatter. Motion uses stationary geometry during each waveform. Supply calibrated complex scattering data for other aspects or extended targets.
- No calibrated measurement or independent full-wave scene was supplied. Absolute field, group delay, plate response and sidelobe accuracy in the intended environment therefore remain unverified. Use [compare_channel.py](../../benchmarks/compare_channel.py) on an exported response and a calibrated complex CSV at the same reference planes. Calibrate once on a separate fixture, hold out positions and materials, and compare without fitting each scene. The tool reports spectral residuals and sampled arrival and spread errors. Set acceptance limits from instrument uncertainty.
