"""Benchmark channel geometry, wideband links and frozen carrier synthesis.

Run from an environment with the intended wheel installed. Output is JSON.
GPU timings include all allocation, transfers and synchronization in the API.
"""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
from statistics import median
import subprocess
import sys
from time import perf_counter_ns

import numpy as np
import raytracing as rt

ROOT = Path(__file__).resolve().parents[1]
ORIGIN = [0, 0, 0]
FREQUENCY = 77e9
DF = 1e6
ERROR_LIMIT = 1e-6


def command(*args):
    try:
        process = subprocess.run(args, cwd=ROOT, capture_output=True, text=True, errors="replace",
                                 timeout=10, check=True)
    except (OSError, subprocess.SubprocessError):
        return None
    return process.stdout.strip()


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def build_details(cache):
    if cache is None:
        return None
    keys = {"CMAKE_BUILD_TYPE", "CMAKE_GENERATOR", "CMAKE_CXX_COMPILER", "CMAKE_CUDA_COMPILER",
            "CMAKE_CACHE_MAJOR_VERSION", "CMAKE_CACHE_MINOR_VERSION", "CMAKE_CACHE_PATCH_VERSION",
            "CMAKE_PROJECT_VERSION", "Eigen3_DIR", "RAYTRACING_ENABLE_CUDA", "CMAKE_CXX_FLAGS_RELEASE"}
    data = {"cache": str(cache.resolve()), "sha256": digest(cache)}
    for line in cache.read_text(encoding="utf-8", errors="replace").splitlines():
        key, _, value = line.partition("=")
        key = key.split(":")[0]
        if key in keys:
            data[key] = value
    for language in ("CXX", "CUDA"):
        for path in (cache.parent / "CMakeFiles").glob(f"*/CMake{language}Compiler.cmake"):
            for key, value in re.findall(r'set\((CMAKE_\w+_COMPILER_(?:ID|VERSION)) "([^"]+)"\)',
                                         path.read_text(encoding="utf-8", errors="replace")):
                data[key] = value
    return data


def peak_rss():
    """Whole-process high-water mark, not incremental allocations of this case."""
    if sys.platform == "win32":
        import ctypes as ct
        from ctypes import wintypes

        class Counters(ct.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD),
                        ("peak", ct.c_size_t), ("other", ct.c_size_t * 7)]

        counters = Counters()
        counters.cb = ct.sizeof(counters)
        get_process = ct.windll.kernel32.GetCurrentProcess
        get_process.restype = wintypes.HANDLE
        if ct.windll.psapi.GetProcessMemoryInfo(wintypes.HANDLE(get_process()), ct.byref(counters), counters.cb):
            return counters.peak
        return None
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)


def metadata(options):
    binary = Path(rt._core.__file__).resolve()
    status = command("git", "status", "--porcelain")
    start = perf_counter_ns()
    cuda = rt.cuda_available()
    probe = (perf_counter_ns() - start) / 1e6
    return dict(utc=datetime.now(timezone.utc).isoformat(), version=rt.__version__,
                revision=command("git", "rev-parse", "HEAD"), dirty=None if status is None else bool(status),
                binary=str(binary), binary_sha256=digest(binary), script_sha256=digest(Path(__file__)),
                python=sys.version, numpy=np.__version__, platform=platform.platform(),
                processor=platform.processor(), logical_cpus=os.cpu_count(),
                build=build_details(options.cmake_cache), cmake=command("cmake", "--version"),
                cuda_available=cuda, cuda_probe_ms=probe,
                gpu=command("nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv"))


def diagnostics(result):
    d = result.diagnostics
    return {key: getattr(d, key) for key in dir(d) if not key.startswith("_")}


def relative_error(values, reference):
    diff = float(np.max(np.abs(values - reference)))
    scale = float(np.max(np.abs(reference)))
    error = diff / scale if scale else diff
    if not np.isfinite(error) or error > ERROR_LIMIT:
        raise RuntimeError(f"Complex error {error:g} exceeds {ERROR_LIMIT:g}")
    return error


class Benchmarks:
    def __init__(self, options):
        self.options = options
        self.metadata = metadata(options)
        self.records = []
        self.backends = [("cpu", 1)]
        if options.threads != 1:
            self.backends.append(("cpu", options.threads))
        if options.backend == "cuda" and not self.metadata["cuda_available"]:
            raise RuntimeError("CUDA was requested but is unavailable in this build or on this host")
        if options.backend != "cpu" and self.metadata["cuda_available"]:
            self.backends.append(("cuda", options.threads))

    def measure(self, case, fn, **params):
        elapsed = []
        for _ in range(self.options.repeats + 1):
            value = None  # release previous return outside timing
            start = perf_counter_ns()
            value = fn()
            elapsed.append((perf_counter_ns() - start) / 1e6)
        row = dict(case=case, backend="cpu", threads=1)
        row.update(params)
        row.update(first_ms=elapsed[0], warm_ms=elapsed[1:], median_ms=median(elapsed[1:]),
                   process_peak_rss_bytes=peak_rss())
        if hasattr(value, "diagnostics"):
            row["diagnostics"] = diagnostics(value)
        self.records.append(row)
        print(f"{case:24s} {row['median_ms']:9.4f} ms   {params}", flush=True)
        return row, value

    def compare(self, case, fn, **params):
        reference = None
        for backend, threads in self.backends:
            row, values = self.measure(case, lambda: fn(backend, threads), backend=backend, threads=threads, **params)
            values = np.asarray(values)
            if reference is None:
                reference, baseline = values, row["median_ms"]
            row.update(relative_complex_error=relative_error(values, reference),
                       output_bytes=values.nbytes, speedup_vs_serial=baseline / row["median_ms"])
        return reference

    def geometry(self):
        tx, rx = rt.Transmitter(ORIGIN), rt.Receiver([1, 0, 0])
        rays = 32 if self.options.quick else 2000
        config = rt.SolverConfig(frequency_hz=FREQUENCY, ray_count=rays, max_reflections=1)
        for count in ((0, 16) if self.options.quick else (0, 16, 128, 1024)):
            scene = rt.Scene()
            for i in range(count):
                scene.add(rt.Sphere([3 + (i % 32) * 0.2, (i // 32) * 0.2, 1], 0.05))
            for bvh in (False, True):
                params = dict(spheres=count, use_bvh=bvh, ray_count=rays, max_reflections=1)
                _, index = self.measure("compile_geometry", lambda: rt.compile_geometry(scene, bvh), **params)
                row, r = self.measure("spherical_scene", lambda: rt.solve_compiled(index, tx, rx, config), **params)
                if not bvh:
                    baseline, reference = row["median_ms"], r
                if row["diagnostics"] != diagnostics(reference):
                    raise RuntimeError("BVH changed path diagnostics")
                np.testing.assert_allclose(r.impulse_response.delays, reference.impulse_response.delays,
                                           rtol=0, atol=1e-13)
                row.update(relative_complex_error=relative_error(r.impulse_response.coefficients,
                                                                reference.impulse_response.coefficients),
                           speedup_vs_linear=baseline / row["median_ms"])

        tube = rt.Scene()
        tube.add(rt.Cylinder([0, 0, -0.25], [0, 0, 1], 0.127, 0.25, False))
        tube.add(rt.Disk([0, 0, -0.5], [0, 0, -1], 0.127))
        index = rt.compile_geometry(tube)
        config = rt.SolverConfig(frequency_hz=FREQUENCY, ray_count=100 if self.options.quick else 1000,
                                 max_reflections=8)
        for shift in (0, 0.005):
            tx, rx = rt.Transmitter([shift, 0, 0]), rt.Receiver([shift, 0, 0])
            self.measure("cylinder", lambda: rt.solve_compiled(index, tx, rx, config),
                         shift_m=shift, ray_count=config.ray_count, max_reflections=config.max_reflections)

        tx, rx = rt.Transmitter(ORIGIN), rt.Receiver([3, 0.2, 0.1])
        config = rt.SolverConfig(frequency_hz=FREQUENCY, max_reflections=0, max_diffractions=1)
        for count in ((1,) if self.options.quick else (1, 8, 32)):
            screens = rt.Scene()
            for i in range(count):
                screens.add(rt.Rectangle([1.5, i * 0.4, 0], [0, 1, 0], [0, 0, 1], 0.15, 1))
            index = rt.compile_geometry(screens)
            self.measure("pec_diffraction", lambda: rt.solve_compiled(index, tx, rx, config),
                         screens=count, edges=len(index.edges), max_diffractions=1, max_reflections=0)

        for model in (rt.Isotropic(), rt.ThinWireDipole(), rt.RectangularAperture()):
            antenna = rt.Antenna(model)
            self.measure("receive_projection", lambda: antenna.receive([1, 0, 0], [0, 0, 1], FREQUENCY),
                         model=type(model).__name__)

    def signals(self):
        links, tones = (4, 64) if self.options.quick else (128, 1024)
        f = FREQUENCY + (np.arange(tones) - tones // 2) * DF
        room = rt.Scene()
        for face in rt.faces(rt.Box([0, 0, 1.5], [5, 4, 1.5], np.eye(3))):
            room.add(face)
        compiled = rt.compile_scene(room)
        tx = rt.Transmitter([0.8, -0.5, 1.3])
        receivers = [rt.Receiver([2.3, y, 1.8]) for y in np.linspace(-1.5, 1.5, links)]
        rx = receivers[0]
        for depth in (0, 1, 2, 3):
            cfg = rt.SolverConfig(frequency_hz=FREQUENCY, max_reflections=depth, max_image_order=max(depth, 1))
            self.measure("room_paths", lambda: rt.solve_compiled(compiled.native, tx, rx, cfg),
                         max_reflections=depth, max_image_order=cfg.max_image_order)

        cfg = rt.SolverConfig(frequency_hz=FREQUENCY, max_reflections=2)
        paths = compiled.find_paths(tx.position, rx.position, cfg)
        params = dict(tones=tones, max_reflections=2, output="matched_port", scene_hash=compiled.scene_hash)
        self.compare("prepared_spectrum", lambda backend, threads:
                     rt.evaluate(paths, tx, rx, f, backend=backend, threads=threads).values, **params)
        h = rt.evaluate(paths, tx, rx, f, threads=1)
        self.measure("sampled_cir", h.to_cir, tones=tones)
        self.compare("receiver_batch", lambda backend, threads:
                     rt.array_channel(compiled, [tx], receivers, f, config=cfg,
                                      backend=backend, threads=threads).values, links=links, **params)

        rng = np.random.default_rng(self.options.seed)
        for count, n in ([(32, 64)] if self.options.quick else [(16, 1024), (1024, 1024), (4096, 4096)]):
            delays = np.sort(rng.uniform(0, 250e-9, count))
            coefficients = (rng.normal(size=count) + 1j * rng.normal(size=count)) / np.sqrt(2 * count)
            offsets = (np.arange(n) - n // 2) * DF
            serial = self.compare("frozen_response", lambda backend, threads:
                                  rt.frozen_response(delays, coefficients, offsets, backend, threads),
                                  paths=count, tones=n)
            sample = np.linspace(0, n - 1, 9, dtype=int)
            reference = coefficients @ np.exp(2j * np.pi * np.outer(delays, offsets[sample]))
            relative_error(serial[sample], reference)

    def run(self):
        self.geometry()
        self.signals()
        settings = dict(backend=self.options.backend, threads=self.options.threads, repeats=self.options.repeats,
                        quick=self.options.quick, seed=self.options.seed, carrier_hz=FREQUENCY, spacing_hz=DF,
                        peak_relative_error_limit=ERROR_LIMIT)
        result = dict(schema=1, metadata=self.metadata, settings=settings, measurements=self.records)
        destination = self.options.output
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"Saved {len(self.records)} measurements to {destination}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "build/benchmarks/channel-performance.json")
    parser.add_argument("--cmake-cache", type=Path, help="CMakeCache.txt from the measured extension build")
    parser.add_argument("--backend", choices=("auto", "cpu", "cuda"), default="auto",
                        help="Compare with serial CPU. Auto runs CUDA if available.")
    parser.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--seed", type=int, default=20261212)
    parser.add_argument("--repeats", type=int, default=3, help="Warm repetitions after one first call")
    parser.add_argument("--quick", action="store_true", help="Small fixtures for CI")
    args = parser.parse_args()
    if args.threads < 1 or args.repeats < 1 or args.seed < 0:
        parser.error("Use positive threads and repeats, and a nonnegative seed")
    Benchmarks(args).run()
