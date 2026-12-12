"""Wideband links with positive propagation phase and frequency on the last axis.

solve_channel evaluates the antenna and every interaction at each tone.
frozen_channel is the carrier-only approximation. Beam sources relaunch
at each frequency. See also layers.frequency_response for a dielectric stack.
"""
from dataclasses import dataclass, field
from functools import cache
import hashlib
import json
import operator
import platform
from types import MappingProxyType
import warnings as _warnings

import numpy as np

from . import _core

__all__ = [
    "CompiledScene", "PathSet", "FrequencyResponse", "SampledCIR", "PowerDelayProfile",
    "compile_scene", "evaluate", "solve_channel", "beam_channel", "array_channel",
    "frozen_channel", "ArrayChannel", "iter_links", "average_pdp",
]


def _array(value, dtype, ndim=None):
    """Copy into immutable storage, including arrays originating in C++."""
    if dtype is float and np.iscomplexobj(value):
        raise ValueError("Expected real-valued input")
    a = np.asarray(value, dtype=dtype)
    if ndim is not None and a.ndim != ndim:
        raise ValueError(f"Expected a {ndim}-dimensional array")
    if not np.isfinite(a).all():
        raise ValueError("Array contains non-finite values")
    return np.frombuffer(a.tobytes(), dtype=a.dtype).reshape(a.shape)


def _frequencies(values):
    f = _array(values, float, 1)
    if not f.size or f[0] <= 0 or np.any(np.diff(f) <= 0):
        raise ValueError("Supply increasing positive absolute frequencies in Hz")
    return f


def _spacing(grid):
    if grid.size < 2:
        raise ValueError("At least two samples are required")
    step = (grid[-1] - grid[0]) / (grid.size - 1)
    atol = 8 * np.spacing(np.max(np.abs(grid)))
    if step <= 0 or not np.allclose(np.diff(grid), step, rtol=1e-9, atol=atol):
        raise ValueError("Expected a uniform increasing grid. Use at_delays for nonuniform tones")
    return step


def _window(window, count):
    if isinstance(window, str):
        choices = {"rectangular": np.ones, "hann": np.hanning,
                   "hamming": np.hamming, "blackman": np.blackman}
        if window not in choices:
            raise ValueError(f"Available windows are {tuple(choices)}")
        window = choices[window](count)
    w = _array(window, float, 1)
    if len(w) != count or np.any(w < -1e-14) or not np.isfinite(w.sum()) or w.sum() <= 0:
        raise ValueError("Window must match the sweep and have positive sum")
    return w


def _freeze(value):
    if isinstance(value, (dict, MappingProxyType)):
        return MappingProxyType({str(k): _freeze(v) for k, v in value.items()})
    if isinstance(value, np.ndarray):
        return _freeze(value.tolist())
    if isinstance(value, (tuple, list)):
        return tuple(_freeze(v) for v in value)
    if isinstance(value, complex):
        return (float(value.real), float(value.imag))
    if isinstance(value, np.generic):
        return _freeze(value.item())
    return value


def _json(value):
    return json.dumps(value, default=dict, sort_keys=True, allow_nan=False)


@cache
def _provenance():
    # Different local builds can have identical version numbers.
    with open(_core.__file__, "rb") as binary:
        digest = hashlib.file_digest(binary, "sha256").hexdigest()
    return {"solver_version": _core.__version__, "native_sha256": digest,
            "python_version": platform.python_version(), "numpy_version": np.__version__,
            "phasor": "exp(-i omega t)", "complex_encoding": "[real, imaginary]"}


def _shaped(a, dtype, shape):
    result = _array(a, dtype)
    if result.shape != shape:
        raise ValueError(f"Expected shape {shape}, found {result.shape}")
    return result


@dataclass(frozen=True, slots=True, eq=False)
class FrequencyResponse:
    """One complex link on absolute tones with optional path-by-frequency data.

    Geometric delays are in seconds. Fields store unprojected peak E in V/m,
    with Cartesian components on the final axis. The native result describes
    discovery geometry, antennas and carrier, which may differ from this sweep.
    """
    frequencies_hz: np.ndarray
    values: np.ndarray
    output: str = "matched_port"
    contributions: np.ndarray | None = None
    delays: np.ndarray | None = None
    vertices: tuple = ()
    kinds: tuple = ()
    path_ids: tuple = ()
    fields: np.ndarray | None = None
    metadata: dict = field(default_factory=dict)
    warnings: tuple = ()
    backend: str = "cpu"
    result: object = field(default=None, repr=False)

    def __post_init__(self):
        f = _frequencies(self.frequencies_hz)
        paths = None if self.contributions is None else _array(self.contributions, complex, 2)
        n = len(paths) if paths is not None else (0 if self.delays is None else len(self.delays))
        if paths is not None and paths.shape[1] != len(f):
            raise ValueError("Expected contributions[path, frequency]")
        vertices = tuple(_array(v, float, 2) for v in self.vertices)
        if any(v.shape[1] != 3 or len(v) < 2 for v in vertices):
            raise ValueError("Each path must have at least two 3D vertices")
        ids = tuple(self.path_ids) if len(self.path_ids) else tuple(range(n))
        kinds = tuple(self.kinds) if len(self.kinds) else ("path",) * n
        if len(ids) != n or len(kinds) != n or (vertices and len(vertices) != n):
            raise ValueError("Path metadata must match the path count")
        meta = {**_provenance(), **self.metadata, "schema": 1, "axes": ["frequency_hz"],
                "path_axes": ["path", "frequency_hz"], "field_axes": ["path", "frequency_hz", "xyz"],
                "field_units": "V/m", "delay_units": "s", "vertex_units": "m"}
        for name, value in dict(
            frequencies_hz=f, values=_shaped(self.values, complex, f.shape), contributions=paths,
            delays=None if self.delays is None else _shaped(self.delays, float, (n,)), vertices=vertices,
            fields=None if self.fields is None else _shaped(self.fields, complex, (n, len(f), 3)),
            kinds=kinds, path_ids=ids, metadata=_freeze(meta), warnings=tuple(self.warnings),
        ).items():
            object.__setattr__(self, name, value)

    @property
    def units(self):
        return {"matched_port": "1", "field": "V/m"}.get(self.output, self.output)

    def received_power_w(self, transmit_power_w=1.0):
        """Received watts per tone if each tone is excited with the given power."""
        if self.output != "matched_port":
            raise ValueError("Power ratios require matched-port calibration")
        if not np.isfinite(transmit_power_w) or transmit_power_w < 0:
            raise ValueError("Expected nonnegative finite input power")
        return transmit_power_w * np.abs(self.values)**2

    def group_delay_s(self, relative_floor_db=-80, *, reference_delay_s=0.0):
        """Positive phase slope divided by 2π, masked across spectral nulls.

        Remove a known delay before unwrapping and add it back afterwards.
        The residual phase change between tones must stay below π in magnitude.
        """
        if not np.isfinite(reference_delay_s):
            raise ValueError("Reference delay must be finite")
        if not np.isfinite(relative_floor_db) or relative_floor_db > 0:
            raise ValueError("Relative floor in dB must be finite and nonpositive")
        amplitude = np.abs(self.values)
        mask = (amplitude > 0) & (amplitude >= amplitude.max() * 10**(relative_floor_db / 20))
        jumps = np.diff(np.r_[False, mask, False].astype(int))
        delay = np.full(len(mask), np.nan)
        for a, b in zip(np.flatnonzero(jumps == 1), np.flatnonzero(jumps == -1)):
            if b - a >= 2:
                f = self.frequencies_hz[a:b]
                residual = self.values[a:b] * np.exp(-2j * np.pi * (f - f[0]) * reference_delay_s)
                phase = np.unwrap(np.angle(residual))
                delay[a:b] = reference_delay_s + np.gradient(phase, f) / (2 * np.pi)
        return delay

    def path_table(self, tone=None):
        """Rows at a tone index, with transmit and receiver look angles in degrees."""
        tone = len(self.values) // 2 if tone is None else operator.index(tone)
        rows = []
        for i, pid in enumerate(self.path_ids):
            row = {"path_id": pid, "kind": self.kinds[i]}
            if self.delays is not None:
                row["delay_s"] = float(self.delays[i])
            if self.contributions is not None:
                row["coefficient"] = self.contributions[i, tone]
            if self.vertices:
                v = self.vertices[i]
                row["length_m"] = np.linalg.norm(np.diff(v, axis=0), axis=1).sum()
                for label, d in (("departure", v[1] - v[0]), ("arrival", v[-2] - v[-1])):
                    row[label + "_azimuth_deg"] = np.degrees(np.arctan2(d[1], d[0]))
                    row[label + "_elevation_deg"] = np.degrees(np.arctan2(d[2], np.hypot(*d[:2])))
            if "interactions" in self.metadata:
                row["interactions"] = self.metadata["interactions"][i]
            rows.append(row)
        return rows

    def at_delays(self, delay_s, *, reference_hz=None, window="rectangular", normalization="peak"):
        """Direct synthesis, using trapezoidal quadrature for nonuniform tones."""
        f, t = self.frequencies_hz, _array(delay_s, float, 1)
        if len(f) < 2:
            raise ValueError("At least two tones are required")
        ref = f[len(f) // 2] if reference_hz is None else float(reference_hz)
        if not np.isfinite(ref):
            raise ValueError("Frequency reference must be finite")
        weights = _window(window, len(f))
        try:
            weights = weights * _spacing(f)
        except ValueError:
            weights = weights * np.diff(np.r_[f[0], (f[1:] + f[:-1]) / 2, f[-1]])
        if normalization == "peak":
            weights /= weights.sum()
        elif normalization != "continuous":
            raise ValueError("Direct synthesis uses peak or continuous normalization")
        result = np.empty(len(t), complex)
        block = max(1, 1_000_000 // len(f))
        for i in range(0, len(t), block):
            phase = np.exp(-2j * np.pi * np.outer(t[i:i + block], f - ref))
            result[i:i + block] = phase @ (weights * self.values)
        return result

    def to_cir(self, reference_hz=None, time_origin_s=0.0, window="rectangular", *,
               nfft=None, normalization="peak", alias="warn", pulse_support_s=0.0):
        """Transform an increasing uniform sweep into one periodic delay record.

        Peak gives unit response to an on-bin constant-amplitude path.
        Energy preserves the windowed sum of squares. Continuous uses Δf and
        has units per second. Convolution uses 1/nfft for digital waveforms
        at sample interval 1/(nfft Δf). Padding does not add bandwidth.
        """
        f = self.frequencies_hz
        df = _spacing(f)
        center = f[len(f) // 2]
        ref = center if reference_hz is None else float(reference_hz)
        if not np.isfinite([ref, time_origin_s, pulse_support_s]).all() or pulse_support_s < 0:
            raise ValueError("Invalid time, frequency reference or pulse support")
        n = len(f) if nfft is None else operator.index(nfft)
        if n < len(f):
            raise ValueError("nfft must cover all supplied tones")
        if alias not in ("raise", "warn", "ignore"):
            raise ValueError("alias must be 'raise', 'warn' or 'ignore'")
        if self.delays is not None and self.delays.size:
            relative = self.delays - time_origin_s
            if relative.min() < -1e-12 / df or relative.max() + pulse_support_s >= 1 / df:
                msg = "Known delays plus pulse support extend beyond the periodic delay interval"
                if alias == "raise":
                    raise ValueError(msg)
                if alias == "warn":
                    _warnings.warn(msg, RuntimeWarning, stacklevel=2)
        w = _window(window, len(f))
        factors = {"peak": 1 / w.sum(), "energy": 1 / np.sqrt(n),
                   "continuous": df, "convolution": 1 / n}
        if normalization not in factors:
            raise ValueError(f"Available normalizations are {tuple(factors)}")
        data = np.zeros(n, complex)
        start = n // 2 - len(f) // 2
        data[start:start + len(f)] = w * self.values * np.exp(-2j * np.pi * (f - center) * time_origin_s)
        delay = time_origin_s + np.arange(n) / (n * df)
        samples = np.fft.fft(np.fft.ifftshift(data)) * factors[normalization]
        samples *= np.exp(-2j * np.pi * (center - ref) * delay)
        return SampledCIR(delay, samples, ref, normalization, w, self)

    def save(self, path):
        """Write numeric arrays and a JSON manifest to a pickle-free NPZ."""
        self._save(path)

    def _save(self, path, cir=None):
        info = dict(output=self.output, metadata=self.metadata, backend=self.backend, units=self.units,
                    kinds=self.kinds, path_ids=self.path_ids, warnings=self.warnings)
        arrays = {k: getattr(self, k) for k in ("frequencies_hz", "values", "contributions", "delays", "fields")
                  if getattr(self, k) is not None}
        if self.vertices:
            arrays["vertices"] = np.concatenate(self.vertices)
            arrays["vertex_offsets"] = np.cumsum([len(v) for v in self.vertices])
        if cir is not None:
            info["cir"] = {"reference_hz": cir.reference_hz, "normalization": cir.normalization,
                           "time_origin_s": cir.time_origin_s, "units": cir.units, "axes": ["delay_s"]}
            arrays.update(samples=cir.samples, delay_s=cir.delay_s, window=cir.window)
        np.savez_compressed(path, manifest=_json(_freeze(info)), **arrays)

    @classmethod
    def load(cls, path):
        """Restore spectral data. The native scene is never deserialized."""
        with np.load(path, allow_pickle=False) as data:
            info = json.loads(data["manifest"].item())
            if info["metadata"]["schema"] != 1:
                raise ValueError("Unsupported channel archive schema")
            info.pop("units")
            info.pop("cir", None)
            if "vertices" in data:
                offsets = data["vertex_offsets"]
                vertices = data["vertices"]
                if offsets.ndim != 1 or not len(offsets) or offsets[-1] != len(vertices):
                    raise ValueError("Invalid path vertex offsets")
                info["vertices"] = np.split(vertices, offsets[:-1])
            arrays = {k: data[k] for k in ("frequencies_hz", "values", "delays", "contributions", "fields")
                      if k in data}
        return cls(**arrays, **info)


@dataclass(frozen=True, slots=True, eq=False)
class SampledCIR:
    delay_s: np.ndarray
    samples: np.ndarray
    reference_hz: float
    normalization: str
    window: np.ndarray
    spectrum: FrequencyResponse

    def __post_init__(self):
        delays = _array(self.delay_s, float, 1)
        _spacing(delays)
        if self.normalization not in ("peak", "continuous", "energy", "convolution"):
            raise ValueError("Unknown impulse-response normalization")
        if not np.isfinite(self.reference_hz):
            raise ValueError("Frequency reference must be finite")
        object.__setattr__(self, "delay_s", delays)
        object.__setattr__(self, "samples", _shaped(self.samples, complex, delays.shape))
        object.__setattr__(self, "window", _window(self.window, len(self.spectrum.values)))

    @property
    def time_origin_s(self):
        return float(self.delay_s[0])

    @property
    def sample_period_s(self):
        return _spacing(self.delay_s)

    @property
    def units(self):
        return self.spectrum.units + ("/s" if self.normalization == "continuous" else "")

    def power_delay_profile(self, *, relative_floor_db=None, noise_power=0.0):
        """Single-realization |h|². Use average_pdp for an ensemble."""
        return average_pdp([self], relative_floor_db=relative_floor_db, noise_power=noise_power)

    def save(self, path):
        """Store sampled data, window, references and the original spectral archive."""
        self.spectrum._save(path, self)

    @classmethod
    def load(cls, path):
        spectrum = FrequencyResponse.load(path)
        with np.load(path, allow_pickle=False) as data:
            settings = json.loads(data["manifest"].item()).get("cir")
            if settings is None:
                raise ValueError("The archive has no sampled CIR")
            return cls(data["delay_s"], data["samples"], settings["reference_hz"],
                       settings["normalization"], data["window"], spectrum)


@dataclass(frozen=True, slots=True, eq=False)
class PowerDelayProfile:
    """Power per delay sample after optional noise subtraction and gating."""
    delay_s: np.ndarray
    power: np.ndarray
    realizations: int
    relative_floor_db: float | None
    noise_power: float
    units: str
    bandwidth_hz: float

    @property
    def first_arrival_s(self):
        keep = np.flatnonzero(self.power)
        return float(self.delay_s[keep[0]]) if keep.size else np.nan

    @property
    def excess_delay_s(self):
        return self.delay_s - self.first_arrival_s

    @property
    def mean_delay_s(self):
        return np.average(self.delay_s, weights=self.power) if self.power.any() else np.nan

    @property
    def rms_delay_spread_s(self):
        if not self.power.any():
            return np.nan
        return np.sqrt(np.average((self.delay_s - self.mean_delay_s)**2, weights=self.power))

    def coherence_bandwidth_hz(self, threshold=0.5):
        """First sampled lag below a correlation threshold, assuming uncorrelated taps.

        Returns NaN if the crossing is outside the measured bandwidth or there is no power.
        """
        if not 0 < threshold < 1:
            raise ValueError("Expected a correlation threshold between zero and one")
        if not self.power.any():
            return np.nan
        n = 8 * len(self.power)
        lag = np.arange(n) / (n * _spacing(self.delay_s))
        correlation = np.abs(np.fft.fft(self.power, n)) / self.power.sum()
        crossing = np.flatnonzero((lag <= self.bandwidth_hz) & (correlation < threshold))
        return lag[crossing[0]] if crossing.size else np.nan


def average_pdp(records, *, relative_floor_db=None, noise_power=0.0):
    """Average power after coherent synthesis within each realization."""
    if not np.isfinite(noise_power) or noise_power < 0:
        raise ValueError("Noise power must be finite and nonnegative")
    if relative_floor_db is not None and (not np.isfinite(relative_floor_db) or relative_floor_db > 0):
        raise ValueError("Relative floor in dB must be finite and nonpositive")
    first, count = None, 0
    for cir in records:
        if first is None:
            first = cir
            power = np.zeros_like(first.delay_s)
        elif (cir.units != first.units or cir.normalization != first.normalization
              or not np.array_equal(cir.delay_s, first.delay_s)
              or not np.array_equal(cir.window, first.window)
              or not np.array_equal(cir.spectrum.frequencies_hz, first.spectrum.frequencies_hz)):
            raise ValueError("Incompatible CIR axes, windows or units")
        power += np.abs(cir.samples)**2
        count += 1
    if first is None:
        raise ValueError("Provide at least one CIR")
    power = np.maximum(power / count - noise_power, 0)
    if relative_floor_db is not None:
        power[power < power.max() * 10**(relative_floor_db / 10)] = 0
    return PowerDelayProfile(first.delay_s, _array(power, float), count, relative_floor_db,
                             noise_power, f"({first.units})²", np.ptp(first.spectrum.frequencies_hz))


def _describe(obj):
    """Serialize public data, including nested options, for reproducibility."""
    if isinstance(obj, (str, int, float, complex, np.ndarray)) or obj is None:
        return obj
    if hasattr(obj, "name") and hasattr(obj, "value"):
        return obj.name
    if isinstance(obj, _core.FarfieldPattern):
        return {"type": "FarfieldPattern", "source": obj.source,
                "export_position": obj.export_position, "export_orientation": obj.export_orientation,
                "frequencies_hz": obj.frequencies_hz}
    if isinstance(obj, (list, tuple)):
        return [_describe(item) for item in obj]
    return {"type": type(obj).__name__, **{
        key: _describe(val) for key in dir(obj)
        if not key.startswith("_") and not callable(val := getattr(obj, key))
    }}


def _scene_hash(geometry):
    return hashlib.sha256(_json(_freeze(geometry)).encode()).hexdigest()


def _port_metadata(tx, rx):
    return {"tx": _describe(tx), "rx": _describe(rx), "field_convention": "peak",
            "reference_planes": "Tx and Rx positions, no cable delay",
            "load": "conjugate matched for matched_port",
            "source_power": "radiated for analytic antennas, selected reference for imported patterns"}


def _settings(config, overrides):
    cfg = _core.SolverConfig() if config is None else config.copy()
    for key, value in overrides.items():
        if key.startswith("_") or not hasattr(cfg, key) or callable(getattr(cfg, key)):
            raise TypeError(f"Unknown solver option {key}")
        setattr(cfg, key, value)
    return cfg


@dataclass(frozen=True, slots=True, eq=False)
class PathSet:
    """Geometry solve. Its placeholder antennas are replaced during evaluation."""
    result: object
    compiled: "CompiledScene"


@dataclass(frozen=True, slots=True, eq=False)
class CompiledScene:
    """Independent native scene with cached geometry queries."""
    native: object
    scene_hash: str
    backend: str
    threads: int
    use_bvh: bool

    @property
    def scene(self):
        return self.native.scene

    @property
    def patch_ids(self):
        return tuple(self.native.patch_ids)

    @property
    def edges(self):
        return tuple(self.native.edges)

    def visible(self, start, end, tolerance=1e-8):
        return self.native.visible(start, end, tolerance)

    def find_paths(self, tx_position, rx_position, config=None, **options):
        cfg = _settings(config, options)
        tx, rx = _core.Transmitter(tx_position), _core.Receiver(rx_position)
        return PathSet(_core.solve_compiled(self.native, tx, rx, cfg), self)


def compile_scene(scene, backend="cpu", *, threads=0, use_bvh=True):
    """Freeze a point scene and build reusable geometry acceleration structures."""
    if backend not in ("cpu", "cuda", "auto") or operator.index(threads) < 0:
        raise ValueError("Invalid backend or thread count")
    native = _core.compile_geometry(scene, use_bvh)
    return CompiledScene(native, _scene_hash(_describe(native.scene)), backend, threads, use_bvh)


def _from_native(native, compiled, tx, rx, f, output, threads):
    meta = _port_metadata(tx, rx)
    interactions = []
    paths = native.result.paths

    def reflection(hit):
        return {"kind": "reflection", "patch_id": hit.patch_index,
                "surface_id": hit.surface_index, "normal": hit.normal}

    for index in native.path_ids:
        path = paths[index]
        d = path.diffraction
        if d is not None:
            sequence = [reflection(d.before)] if d.before is not None else []
            sequence.append({"kind": "diffraction", "edge": _describe(d.edge),
                             "phi_incident": d.phi_incident, "phi_outgoing": d.phi_outgoing,
                             "sin_beta": d.sin_beta})
            if d.after is not None:
                sequence.append(reflection(d.after))
            interactions.append(sequence)
        else:
            interactions.append([reflection(r) for r in path.refinement.geometry.reflections])
    meta.update(scene_hash=compiled.scene_hash, config=_describe(native.result.config),
                interactions=interactions, diagnostics=_describe(native.result.diagnostics),
                threads=threads, use_bvh=compiled.use_bvh)
    return FrequencyResponse(f, native.values, output, contributions=native.contributions,
                             delays=native.delays, vertices=native.vertices, kinds=native.kinds,
                             path_ids=native.path_ids, fields=native.fields, metadata=meta,
                             backend=native.backend, warnings=native.warnings, result=native.result)


def evaluate(paths, tx, rx, frequencies_hz, output="matched_port", *, backend=None, threads=None):
    """Re-evaluate fixed geometry at new tones or antenna orientations.

    The returned .result retains the discovery solve with its original antennas.
    Re-run find_paths when changing endpoint positions or propagation geometry.
    """
    f = _frequencies(frequencies_hz)
    scene = paths.compiled
    threads = scene.threads if threads is None else threads
    native = _core.evaluate_spectrum(paths.result, tx, rx, f, output, threads,
                                     scene.backend if backend is None else backend)
    return _from_native(native, scene, tx, rx, f, output, threads)


def solve_channel(scene, tx, rx, frequencies_hz, config=None, *, output="matched_port",
                  backend=None, threads=None, **options):
    """One point-to-point link, with field or matched_port output.

    Field returns the receive antenna projection of the raw peak field in V/m.
    Matched_port returns the dimensionless ratio of matched port waves.
    Keyword overrides such as max_reflections and max_diffractions apply only
    to this call. Pass a CompiledScene for repeated links.
    """
    compiled = scene if isinstance(scene, CompiledScene) else compile_scene(scene)
    f = _frequencies(frequencies_hz)
    cfg = _settings(config, options)
    threads = compiled.threads if threads is None else threads
    native = _core.solve_spectrum(compiled.native, tx, rx, cfg, f, output, cfg.max_diffractions, threads,
                                  compiled.backend if backend is None else backend)
    return _from_native(native, compiled, tx, rx, f, output, threads)


def frozen_channel(response, frequencies_hz, *, backend="cpu", threads=0):
    """Apply only offset phase to already grouped carrier coefficients."""
    f = _frequencies(frequencies_hz)
    offsets = f - response.frequency_hz
    backend = _core.frozen_backend(backend, len(response.delays), len(f))
    values = _core.frozen_response(response.delays, response.coefficients, offsets, backend, threads)
    return FrequencyResponse(f, values, "carrier coefficient", delays=response.delays, backend=backend,
                             metadata={"carrier_hz": response.frequency_hz, "threads": threads,
                                       "carrier_coefficients": response.coefficients,
                                       "approximation": "frozen grouped carrier taps"})


def beam_channel(scene, sources, point, frequencies_hz, config=None, *, analyzer=(1, 0, 0),
                 aperture_order=8, threads=0):
    """Re-launch all sources per tone and return the Hermitian-projected field.

    Pass a callable of frequency for tone-dependent beams or aperture data.
    Supply a Rectangle instead of a point to average E coherently over an
    aperture using aperture_order quadrature nodes per dimension.
    A numerical beamlet is not a separate physical path. The returned fields
    contain one coherent vector sum, including launch phase and off-axis terms.
    """
    f = _frequencies(frequencies_hz)
    a = _shaped(analyzer, complex, (3,))
    if not np.isclose(np.linalg.norm(a), 1, rtol=1e-10, atol=1e-12):
        raise ValueError("Supply a unit analyzer")
    aperture = isinstance(point, _core.Rectangle)
    p = point if aperture else _shaped(point, float, (3,))
    scene = scene.compiled()
    beam = _core.beam
    cfg = beam.SolverConfig() if config is None else config
    options = {k: getattr(cfg, k) for k in ("max_interactions", "max_distance", "min_power_fraction",
                                            "max_branches", "max_loss_ratio")}
    warnings = {}
    fields = np.empty((len(f), 3), complex)
    for i, frequency in enumerate(f):
        src = sources(frequency) if callable(sources) else sources
        sim = beam.solve(scene, src, beam.SolverConfig(frequency_hz=frequency, **options))
        fields[i] = sim.aperture_field(p, aperture_order, threads) if aperture else sim.field_at(p)
        warnings.update(dict.fromkeys(sim.warnings))
    values = fields @ a.conj()
    metadata = {"analyzer": a, "receiver": _describe(p), "config": options, "threads": threads,
                "aperture_order": aperture_order if aperture else None, "reference_planes": "source launch planes",
                "scene_hash": _scene_hash(_describe(scene)), "field_convention": "peak",
                "sources": "frequency callback" if callable(sources) else _describe(sources)}
    return FrequencyResponse(f, values, "field", contributions=values[None, :], fields=fields[None, :, :],
                             kinds=("coherent beam sum",), warnings=tuple(warnings), metadata=metadata)


@dataclass(frozen=True, slots=True, eq=False)
class ArrayChannel:
    """Exact element responses indexed [snapshot, rx_port, tx_port, frequency]."""
    times_s: np.ndarray
    frequencies_hz: np.ndarray
    values: np.ndarray
    output: str
    backend: str = "cpu"
    metadata: dict = field(default_factory=dict)

    def __post_init__(self):
        times, f = _times(self.times_s), _frequencies(self.frequencies_hz)
        values = _array(self.values, complex, 4)
        if values.shape[0] != len(times) or values.shape[-1] != len(f) or not values.size:
            raise ValueError("Expected values[snapshot, rx_port, tx_port, frequency]")
        meta = {**_provenance(), **self.metadata, "schema": 1,
                "axes": ["snapshot", "rx_port", "tx_port", "frequency_hz"]}
        object.__setattr__(self, "times_s", times)
        object.__setattr__(self, "frequencies_hz", f)
        object.__setattr__(self, "values", values)
        object.__setattr__(self, "metadata", _freeze(meta))

    def link(self, snapshot, rx_port, tx_port):
        return FrequencyResponse(self.frequencies_hz, self.values[snapshot, rx_port, tx_port],
                                 self.output, backend=self.backend,
                                 metadata={**self.metadata, "time_s": self.times_s[snapshot],
                                           "rx_port": rx_port, "tx_port": tx_port})

    def save(self, path):
        info = dict(output=self.output, metadata=self.metadata, backend=self.backend)
        np.savez_compressed(path, times_s=self.times_s, frequencies_hz=self.frequencies_hz,
                            values=self.values, manifest=_json(info))

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as data:
            info = json.loads(data["manifest"].item())
            if info["metadata"]["schema"] != 1:
                raise ValueError("Unsupported array archive schema")
            return cls(data["times_s"], data["frequencies_hz"], data["values"], **info)


def _ports(ports, time):
    values = tuple(ports(time) if callable(ports) else ports)
    if not values:
        raise ValueError("At least one port is required at each end")
    return values


def _times(times_s):
    times = _array(times_s, float, 1)
    if not len(times) or np.any(np.diff(times) <= 0):
        raise ValueError("Supply increasing snapshot times")
    return times


def iter_links(scene, transmitters, receivers, frequencies_hz, *, times_s=(0,), tone_block=None, **options):
    """Stream (snapshot, Rx, Tx, tone slice, response) one link block at a time.

    Port lists may be callables returning the active ports at each time in
    seconds. Each element pair is traced independently at its true positions.
    """
    compiled = scene if isinstance(scene, CompiledScene) else compile_scene(scene)
    f = _frequencies(frequencies_hz)
    block = len(f) if tone_block is None else operator.index(tone_block)
    if block <= 0:
        raise ValueError("tone_block must be positive")
    cfg = _settings(options.pop("config", None), {k: options.pop(k) for k in list(options)
                                                if k not in ("output", "threads", "backend")})
    cfg.frequency_hz = f[0]
    shape = None
    for t, time in enumerate(_times(times_s)):
        txs, rxs = _ports(transmitters, time), _ports(receivers, time)
        if shape is not None and shape != (len(txs), len(rxs)):
            raise ValueError("Port counts must stay constant over snapshots")
        shape = len(txs), len(rxs)
        for r, rx in enumerate(rxs):
            for s, tx in enumerate(txs):
                paths = compiled.find_paths(tx.position, rx.position, cfg)
                for start in range(0, len(f), block):
                    tones = slice(start, min(start + block, len(f)))
                    yield t, r, s, tones, evaluate(paths, tx, rx, f[tones], **options)


def array_channel(scene, transmitters, receivers, frequencies_hz, *, times_s=(0,), **options):
    """Collect an exact MIMO sweep. Use iter_links to keep individual path data."""
    times, f = _times(times_s), _frequencies(frequencies_hz)

    def port_source(source):
        first = _ports(source, times[0])
        if callable(source):
            return first, lambda time: first if time == times[0] else source(time)
        return first, first

    tx0, transmitters = port_source(transmitters)
    rx0, receivers = port_source(receivers)
    values = np.empty((len(times), len(rx0), len(tx0), len(f)), complex)
    backends = set()
    for t, r, s, tones, h in iter_links(scene, transmitters, receivers, f, times_s=times, **options):
        values[t, r, s, tones] = h.values
        backends.add(h.backend)
    meta = {k: h.metadata[k] for k in ("scene_hash", "config", "threads", "use_bvh")}
    return ArrayChannel(times, f, values, h.output, "+".join(sorted(backends)), meta)
