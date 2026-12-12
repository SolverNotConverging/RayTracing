# RayTracing

Compute polarized electromagnetic channels, sampled impulse responses and radar echoes in C++20 and Python. The solver uses SI units and the `exp(−iωt)` convention. A delayed signal has **positive** spectral phase `+2πfτ`.

[Validation and limitations](docs/cir-upgrade/validation.md) · [Examples](examples) · [Benchmarks](benchmarks/README.md) · [Changelog](CHANGELOG.md)

## Build

The Python package requires Python 3.14+, NumPy 2.3+, CMake 4.2+, Eigen3 including its FFT headers, and a C++20 compiler. Install from this checkout in the environment where the examples will run. The visualization and test dependencies are optional.

```bash
python -m pip install ".[dev]"
python -m pytest -q tests/python
python examples/python/wideband.py --plot
python examples/python/radar_echo.py --plot
```

For numerical use alone install `.`. For plotting install `".[viz]"`. On Windows with vcpkg, use an x64 Developer PowerShell and set `$env:CMAKE_TOOLCHAIN_FILE = 'C:/opt/vcpkg/scripts/buildsystems/vcpkg.cmake'` before building. Check `rt.__version__` and `rt.__file__` when an IDE loads an older wheel.

## Communications link

A small conducting screen blocks the direct ray. A second plane reflects energy around it. Compile the static scene once, find paths for each pair of port positions, and reuse the geometry when changing antennas or frequency.

```python
import numpy as np
import raytracing as rt

scene = rt.Scene()
scene.add(rt.Rectangle([1, 0, 0], [0, 1, 0], [0, 0, 1], 0.25, 0.4))
scene.add(rt.Rectangle([1, 1.4, 0], [1, 0, 0], [0, 0, 1], 1.5, 1))
tx, rx = rt.Transmitter([0, 0, 0]), rt.Receiver([2, 0, 0])
f = 10e9 + (np.arange(256) - 128) * 4e6
compiled = rt.compile_scene(scene)
paths = compiled.find_paths(tx.position, rx.position, max_reflections=1, max_diffractions=1)
h = rt.evaluate(paths, tx, rx, f, output="matched_port")
cir = h.to_cir(reference_hz=10e9, window="hann", nfft=1024, alias="raise")
pdp = cir.power_delay_profile(relative_floor_db=-40)
for row in h.path_table():
    print(row["kind"], row["delay_s"] * 1e9, "ns")
print(h.warnings)
print("RMS delay spread (ns)", pdp.rms_delay_spread_s * 1e9)
h.save("link.npz")
```

- `rt.solve_channel(scene, tx, rx, f, ...)` combines discovery and evaluation. `h.values` is the coherent sum. `h.contributions[path, tone]` and `h.fields[path, tone, xyz]` retain each complex port contribution and incident electric field. `h.result` describes the discovery solve. `rt.inspect_paths(h)` links the path table to the 3D scene.
- `matched_port` gives a dimensionless power-wave ratio. For aligned lossless isotropic ports in free space, `|H| = λ/(4πR)`. `output="field"` gives a receive-pattern projection of the peak field in V/m. Antenna power reference, receive calibration, port origins and polarization affect the comparison with measurements.
- `rt.solve` gives carrier taps. `rt.frozen_channel` applies only the offset phase to these taps. Use `rt.evaluate` for a new evaluation of antenna patterns, material response, propagation phase and edge coefficients at each tone. Recompute geometry after moving endpoints or modifying a scene.
- `rt.array_channel` returns axes `[snapshot, rx_port, tx_port, frequency]`. `rt.iter_links` streams blocks with per-path information. `FrequencyResponse`, `SampledCIR` and `ArrayChannel` support `.save(path)` and `.load(path)` using numeric arrays and JSON metadata.

### Reading the CIR

For increasing, uniformly spaced tones the period is `1/Δf` and the sample spacing is `1/(nfft Δf)`. This example has a 250 ns period. Padding interpolates the display. Bandwidth and window determine physical resolution. The transform uses a negative exponential and defaults to unit peak for a flat, on-bin arrival. Use `normalization="convolution"` for a sampled waveform, `"energy"` for a unitary transform, or `"continuous"` for integration in Hz. For irregular grids use `h.at_delays(...)`. Choose `time_origin_s` and `pulse_support_s` so arrivals fit in the record.

Use `rt.plot_channel(h)` for magnitude, phase, group delay and sampled arrivals. `rt.plot_pdp(pdp)` plots gated power for this realization. `rt.average_pdp` averages separate records. Closely spaced arrivals combine coherently before detection.

## Radar

Supply a complex scattering amplitude in metres or declare the phase associated with an RCS. The environment should exclude geometry already represented by the same target. The following example uses the frequency grid and transmitter above.

```python
rx0 = rt.Receiver(tx.position)
target = rt.radar.PointTarget.from_rcs([6, 0, 0], rcs_m2=1.0, phase_rad=np.pi / 4)
echo = rt.radar.simulate(rt.Scene(), tx, rx0, target, f)
print(echo.ranges_m())
record = echo.received.to_cir(normalization="convolution")
pulse = rt.radar.pulse(record, [1, 1, 1, -1, -1, 1, -1])
```

`echo.target`, `.background`, `.leakage` and `.received` separate scattering, environmental returns, coupling and filtered measurement. Set `multipath=True` with `target_config` for one scattering event between two independently traced legs. In bistatic geometry use `path_lengths_m()`. Only monostatic free-space equivalent range uses `cτ/2`. See [radar_echo.py](examples/python/radar_echo.py) for coherent motion, matched filtering and range–Doppler. `rt.radar.fmcw` simulates a sampled chirp and dechirping.

## Material transmission and beams

Point scene surfaces are reflecting boundaries. Use `rt.layers` for transmission between ports on opposite sides of a finite parallel stack. The front rectangle defines the footprint and its normal points into the stack. Each internal round trip in a single slab costs two bounces.

```python
front = rt.Rectangle([0.4, 0, 0], [0, 1, 0], [0, 0, 1], 2, 2)
slab = rt.layers.Stack(front, [rt.layers.Layer(0.1, rt.Material.dielectric(4 + 0.02j))])
through = rt.layers.frequency_response(slab, tx, rx, f, max_internal_reflections=4)
print(through.delays)
```

`Stack.plane_wave` uses the coherent infinite-stack solution. For paraxial illumination and dielectric volumes use the Gaussian solver. `rt.beam_channel` relaunches the source at every tone, optionally averaging the field over a rectangular receiver.

```python
from raytracing import beam

volume = beam.Scene()
volume.add_volume(rt.Box([0, 0, 0.5], [1, 1, 0.01]), rt.Material.dielectric(4 + 0.02j))
result = beam.solve(volume, beam.GaussianBeam(waist_radius=0.1), beam.SolverConfig(frequency_hz=10e9))
print(result.field_at([0, 0, 1]))
```

Use `rt.plot_beam_footprint(result)` to inspect projected contours, aperture clipping cautions and branch power. `rt.show_paths(h.result, show_edges=True, show_rejected=True)` shows the discovery geometry and highlights blocking surfaces.

## Choosing a search and backend

- Planar direct and first-order paths use finite image geometry. `max_reflections` limits reflection count. `max_image_order` and `image_budget` bound additional image trials. Longer sequences and curved surfaces use sampled discovery and refinement. Increase `max_distance` above its 20 m default for longer total paths. Check `result.diagnostics` and `result.warnings`.
- `max_diffractions=1` enables polarized UTD on straight PEC screen edges and convex wedges. `mixed_diffraction=True` adds one planar reflection before or after diffraction. Endpoint scattering, dielectric wedges, smooth rims, creeping waves and multiple diffraction remain outside the model. A receiver caustic retains geometry without a point field.
- CPU is the default. Use `threads=1` for a serial reference or `threads=0` for automatic scheduling. Enable CUDA at build time with `-DRAYTRACING_ENABLE_CUDA=ON` and the appropriate `-DCMAKE_CUDA_ARCHITECTURES`. For pip pass these in `CMAKE_ARGS`. Check `rt.cuda_available()`. `backend="cuda"` offloads phase synthesis and summation. Geometry, material and antenna calculations stay on the CPU. `"auto"` uses CPU for full spectra and considers CUDA for large frozen sums.
- Gaussian beams follow their axes through volumes. They require weak loss and paraxial divergence. Clipping warnings indicate where treating the whole beam as intercepted can fail. The finite layer solver also assumes weak loss. Check the [model limits and numerical evidence](docs/cir-upgrade/validation.md) before interpreting absolute levels.

## C++ library

```bash
cmake -S . -B build/native -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build/native --config Release
ctest --test-dir build/native -C Release --output-on-failure
cmake --install build/native --config Release --prefix build/sdk
```

Set `CMAKE_PREFIX_PATH` to the absolute SDK prefix. Use `find_package(RayTracing 1 CONFIG REQUIRED)` and link `RayTracing::RayTracing`. The umbrella header is `<raytracing/raytracing.hpp>`. [wideband.cpp](examples/cpp/wideband.cpp) runs the same blocked link and direct radar checks. The [benchmark guide](benchmarks/README.md) covers performance, reference data and measured channel comparisons.
