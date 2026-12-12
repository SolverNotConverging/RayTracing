"""Free-space, single-scattering radar and complex baseband processing.

The echo phase increases with path length. A positive Doppler frequency
denotes approach under the exp(-i omega t) convention. The slow-time
model freezes positions during each waveform and retraces between pulses.
"""
from dataclasses import dataclass
import math

import numpy as np

from . import _core
from .channel import (
    ArrayChannel, CompiledScene, FrequencyResponse, _array, _frequencies, _port_metadata,
    _describe, _ports, _shaped, _spacing, _times, _window, compile_scene, evaluate, solve_channel,
)

_C = _core.SPEED_OF_LIGHT


def _unit(vector):
    v = _shaped(vector, float, (3,))
    if np.linalg.norm(v) == 0:
        raise ValueError("Expected a nonzero direction")
    return _array(v / np.linalg.norm(v), float)


def _basis(look, up):
    # Both bases face the target, so co-polar monostatic scattering is diagonal.
    v = up - (up @ look) * look
    if np.linalg.norm(v) < 1e-10:
        axis = np.eye(3)[np.argmin(np.abs(look))]
        v = axis - (axis @ look) * look
    v /= np.linalg.norm(v)
    return np.column_stack((v, np.cross(v, look)))


def _matrix(amplitude):
    a = _array(amplitude, complex)
    if a.ndim == 0:
        return _array(np.eye(2) * a, complex)
    if a.shape != (2, 2):
        raise ValueError("Scattering must be a complex scalar or a 2×2 matrix in metres")
    return a


@dataclass(frozen=True, slots=True, eq=False)
class PointTarget:
    """Scattering amplitude in metres, referenced to position at t=0.

    Supply a complex scalar, a complex matrix [outgoing V/H, incoming V/H]
    or a function (frequency_hz, incoming_direction, outgoing_direction)
    returning either. Directions follow propagation. On both legs V is the
    projection of up onto the transverse plane, H = V × look where look
    points from the port to the target. At a pole the least-aligned global
    axis supplies V. The matrix maps these bases without conjugation.
    """
    position: np.ndarray
    scattering_m: object
    velocity_m_per_s: np.ndarray = (0, 0, 0)
    up: np.ndarray = (0, 0, 1)
    target_id: str | None = None

    def __post_init__(self):
        for name in ("position", "velocity_m_per_s"):
            object.__setattr__(self, name, _shaped(getattr(self, name), float, (3,)))
        object.__setattr__(self, "up", _unit(self.up))
        if not callable(self.scattering_m):
            object.__setattr__(self, "scattering_m", _matrix(self.scattering_m))

    @classmethod
    def from_rcs(cls, position, rcs_m2, *, phase_rad, **kwargs):
        """An RCS alone supplies no coherent phase. Declare one explicitly."""
        if not np.isfinite([rcs_m2, phase_rad]).all() or rcs_m2 < 0:
            raise ValueError("Supply nonnegative RCS and a finite phase")
        amplitude = np.sqrt(rcs_m2 / (4 * np.pi)) * np.exp(1j * phase_rad)
        return cls(position, amplitude, **kwargs)


def _monostatic(incoming, outgoing):
    if np.linalg.norm(incoming + outgoing) > 1e-10:
        raise ValueError("This target law is restricted to exact backscatter")


def pec_sphere(position, radius_m, **kwargs):
    """PEC sphere with exact far-field backscatter via the Mie series.

    Uses outgoing Riccati-Hankel functions. Their Wronskian gives the
    difference of the electric and magnetic coefficients without subtracting
    nearly equal terms. The sphere is represented only by its scattering law.
    """
    if not np.isfinite(radius_m) or radius_m <= 0:
        raise ValueError("Sphere radius must be positive")

    def backscatter(frequency_hz, incoming, outgoing):
        _monostatic(incoming, outgoing)
        k = 2 * np.pi * frequency_hz / _C
        x = k * radius_m
        if x < 1e-5:
            return 1.5 * radius_m * x**2  # leading Rayleigh term
        exponential = np.exp(1j * x)
        prev, current = -1j * exponential, -(1 + 1j / x) * exponential
        total = 0j
        for n in range(1, math.ceil(x + 5 * np.cbrt(x) + 10) + 1):
            derivative = prev - n / x * current
            total += (-1)**n * (2 * n + 1) * (-1j / (current * derivative))
            prev, current = current, (2 * n + 1) / x * current - prev
        return total / (2j * k)

    backscatter.model = {"law": "PEC sphere Mie backscatter", "radius_m": radius_m}
    return PointTarget(position, backscatter, **kwargs)


def pec_plate(position, width_m, height_m, u, v, **kwargs):
    """Far-field monostatic physical optics for a large, two-sided PEC plate.

    Uses a uniform illuminated current with no edge correction, curvature or
    partial shadowing. Axes u and v lie along width and height respectively.
    Do not also add the same plate to the reflecting scene.
    """
    u, v = _unit(u), _unit(v)
    if abs(u @ v) > 1e-10 or not np.isfinite([width_m, height_m]).all() or min(width_m, height_m) <= 0:
        raise ValueError("Expected positive dimensions and orthogonal axes")
    normal = np.cross(u, v)

    def backscatter(frequency_hz, incoming, outgoing):
        _monostatic(incoming, outgoing)
        wavelength = _C / frequency_hz
        illumination = abs(normal @ incoming)
        return (1j * width_m * height_m * illumination / wavelength
                * np.sinc(2 * width_m * (incoming @ u) / wavelength)
                * np.sinc(2 * height_m * (incoming @ v) / wavelength))

    backscatter.model = {"law": "PEC plate physical optics", "width_m": width_m,
                         "height_m": height_m, "u": u, "v": v}
    return PointTarget(position, backscatter, **kwargs)


@dataclass(frozen=True, slots=True, eq=False)
class RadarResponse:
    """Individual matched-port terms and the filtered coherent measurement."""
    target: FrequencyResponse
    background: FrequencyResponse
    leakage: FrequencyResponse
    received: FrequencyResponse
    monostatic: bool

    def path_lengths_m(self):
        """Bistatic path sum or total monostatic distance, excluding cables."""
        return _C * self.target.delays

    def ranges_m(self):
        if not self.monostatic:
            raise ValueError("Bistatic delay determines a path sum. Use path_lengths_m instead")
        return self.path_lengths_m() / 2


def _spectrum(value, f):
    if isinstance(value, FrequencyResponse):
        if value.output != "matched_port" or not np.array_equal(value.frequencies_hz, f):
            raise ValueError("Combining responses requires the same tones and matched-port calibration")
        return value.values
    if callable(value):
        value = value(f)
    return _array(np.broadcast_to(value, f.shape), complex)


def _scatter_field(target, f, incoming, outgoing, incident):
    """Map Cartesian incident E to the outgoing rE at the target phase centre."""
    launch = incident @ _basis(incoming, target.up)
    scatter = target.scattering_m
    if callable(scatter):
        matrices = [_matrix(scatter(hz, incoming.copy(), outgoing.copy())) for hz in f]
        projected = np.einsum("fij,fj->fi", matrices, launch)
    else:
        projected = launch @ scatter.T
    return projected @ _basis(-outgoing, target.up).T


def _receive(tx, rx, f, look, fields):
    values = np.empty(len(f), complex)
    for i, frequency in enumerate(f):
        power = tx.antenna.reference_power(frequency)
        factor = _C / (frequency * 4 * np.pi) * np.sqrt(2 * np.pi / (_core.FREE_SPACE_IMPEDANCE * power))
        values[i] = factor * rx.antenna.receive(look, fields[i], frequency)
    return values


def _scatter(target, position, tx, rx, f):
    if not callable(target.scattering_m):
        return _core.direct_echo(tx, rx, position, target.scattering_m, target.up, f)
    a, b = position - tx.position, rx.position - position
    rt, rr = np.linalg.norm(a), np.linalg.norm(b)
    if min(rt, rr) == 0:
        raise ValueError("A target cannot coincide with a port")
    incoming, outgoing = a / rt, b / rr
    delay = (rt + rr) / _C
    launch = np.array([tx.antenna.farfield(incoming, hz) for hz in f])
    emitted = _scatter_field(target, f, incoming, outgoing, launch)
    phase = np.exp(2j * np.pi * np.remainder(f * delay, 1))
    fields = emitted * phase[:, None] / (rt * rr)
    return _receive(tx, rx, f, -outgoing, fields), fields, delay


def _leg_labels(link):
    """Track planar patches and physical edges, even if other paths disappear."""
    labels, counts = [], {}
    paths = link.result.paths
    for index in link.path_ids:
        path = paths[index]
        if path.diffraction is not None:
            d = path.diffraction
            edge = d.edge
            label = "edge" + str(sorted([edge.start.tolist(), edge.end.tolist()]))
            if d.before is not None:
                label = f"reflect[{d.before.patch_index}]-" + label
            if d.after is not None:
                label += f"-reflect[{d.after.patch_index}]"
        else:
            patches = [r.patch_index for r in path.refinement.geometry.reflections]
            label = "reflect" + str(patches) if patches else "direct"
        rank = counts.get(label, 0)
        counts[label] = rank + 1
        labels.append(f"{label}#{rank}" if rank else label)
    return labels


def _target_paths(scene, tx, rx, target, position, key, f, config, warnings):
    """One target interaction between independently solved environment paths."""
    probe = _core.Receiver(position)
    forward = solve_channel(scene, tx, probe, f, config, output="field")
    warnings.update(dict.fromkeys(forward.warnings))
    if not forward.vertices:
        return
    reverse_paths = scene.find_paths(rx.position, position, config, frequency_hz=f[0])
    # The receive leg is the transpose of its reverse Green dyadic. Launch
    # two orthonormal real transverse probes from Rx and project at the target.
    # No conjugation, extra free-space scaling or extra propagation phase.
    probes = [_core.Transmitter(rx.position, _core.Isotropic(p))
              for p in (_core.Polarization.VERTICAL, _core.Polarization.HORIZONTAL)]
    reverse = [evaluate(reverse_paths, source, probe, f, output="field") for source in probes]
    returning = reverse[0]
    warnings.update(dict.fromkeys(returning.warnings))
    fwd_ids, back_ids = _leg_labels(forward), _leg_labels(returning)
    for j, back in enumerate(returning.vertices):
        look = _unit(back[1] - rx.position)
        outgoing = _unit(back[-2] - position)
        basis = np.array([p.antenna.farfield(look, f[0]) for p in probes])
        for i, front in enumerate(forward.vertices):
            incoming = _unit(position - front[-2])
            emitted = _scatter_field(target, f, incoming, outgoing, forward.fields[i])
            projections = np.array([np.sum(h.fields[j] * emitted, axis=1) for h in reverse])
            fields = projections.T @ basis
            amplitude = _receive(tx, rx, f, look, fields)
            name = key if fwd_ids[i] == back_ids[j] == "direct" else f"{key}|{fwd_ids[i]}|{back_ids[j]}"
            yield (name, amplitude, fields, forward.delays[i] + returning.delays[j],
                   np.vstack((front, back[-2::-1])))


def simulate(scene, tx, rx, targets, frequencies_hz, *, time_s=0.0, background=False,
             leakage=0, tx_response=1, rx_response=1, reference_delay_s=0.0,
             subtract_background=False, background_config=None, multipath=False, target_config=None):
    """Sum visible target echoes in vacuum, independently of other propagation.

    Pass a scene containing only the environment. Direct legs must be clear.
    With multipath=True, target_config applies independently to each leg.
    Pair all discovered Tx→target and reciprocal target→Rx paths, including
    single-edge diffraction when enabled. The output size grows as their
    product. Targets interact once and do not shadow one another. Use a
    scattering law valid at all resulting aspects. The PEC sphere and plate
    helpers only support backscatter. Curved branches sharing one sequence
    are distinguished by discovery order and may swap during motion.

    Set background=True to solve the environment or provide a calibrated
    complex reference spectrum. Filters and positive cable delay apply to
    the sum after optional coherent subtraction. Component spectra stay raw.
    """
    f = _frequencies(frequencies_hz)
    if not np.isfinite([time_s, reference_delay_s]).all():
        raise ValueError("Time and reference delay must be finite")
    compiled = scene if isinstance(scene, CompiledScene) else compile_scene(scene)
    if target_config is not None and not multipath:
        raise ValueError("target_config applies only with multipath=True")
    for config in (target_config, background_config):
        if config is not None and not config.background.equivalent(_core.Material.vacuum()):
            raise ValueError("Radar target and background paths require vacuum")
    for hz in f:
        tx.antenna.validate(hz)
        rx.antenna.validate(hz)
    if isinstance(targets, PointTarget):
        targets = (targets,)
    amplitudes, fields, delays, vertices = [], [], [], []
    ids, blocked, manifest, warnings = [], [], {}, {}
    for i, target in enumerate(targets):
        key = str(i) if target.target_id is None else str(target.target_id)
        if key in manifest:
            raise ValueError("Radar target IDs must be unique")
        position = target.position + target.velocity_m_per_s * time_s
        scatter = target.scattering_m
        if callable(scatter):
            scatter = getattr(scatter, "model", {"callback": getattr(scatter, "__qualname__", type(scatter).__name__)})
        manifest[key] = {"position_m": position, "velocity_m_per_s": target.velocity_m_per_s,
                         "up": target.up, "scattering_m": scatter}
        if any(np.array_equal(p, position) for p in (tx.position, rx.position)):
            raise ValueError("A target cannot coincide with a port")
        if multipath:
            paths = _target_paths(compiled, tx, rx, target, position, key, f, target_config, warnings)
        elif (_core.visible(compiled.native, tx.position, position)
              and _core.visible(compiled.native, position, rx.position)):
            paths = [(key, *_scatter(target, position, tx, rx, f), [tx.position, position, rx.position])]
        else:
            paths = ()
        before = len(ids)
        for name, amplitude, field, delay, path_vertices in paths:
            amplitudes.append(amplitude)
            fields.append(field)
            delays.append(delay)
            ids.append(name)
            vertices.append(path_vertices)
        if len(ids) == before:
            blocked.append(key)
    cfg = _describe(target_config or _core.SolverConfig()) if multipath else None
    if cfg is not None:
        cfg["frequency_hz"] = f[0]
    meta = dict(_port_metadata(tx, rx), scene_hash=compiled.scene_hash, time_s=time_s,
                targets=manifest, blocked=blocked, scattering_basis="projected up, V cross port look",
                multipath=multipath, target_config=cfg, leg_backend=compiled.backend if multipath else "direct",
                leg_threads=compiled.threads, use_bvh=compiled.use_bvh)
    terms = np.asarray(amplitudes, complex).reshape(len(ids), len(f))
    target_echo = FrequencyResponse(
        f, terms.sum(axis=0), contributions=terms, delays=delays, vertices=vertices,
        path_ids=ids, kinds=("target",) * len(ids), metadata=meta, warnings=tuple(warnings),
        fields=np.asarray(fields, complex).reshape(len(ids), len(f), 3),
    )
    if background is True:
        env = solve_channel(compiled, tx, rx, f, background_config)
    else:
        env = FrequencyResponse(f, _spectrum(background, f))
    leak = FrequencyResponse(f, _spectrum(leakage, f))
    tx_filter, rx_filter = _spectrum(tx_response, f), _spectrum(rx_response, f)
    gain = tx_filter * rx_filter * np.exp(2j * np.pi * f * reference_delay_s)
    signal = target_echo.values + leak.values
    if not subtract_background:
        signal += env.values
    known_delays = list(delays)
    if not subtract_background and env.delays is not None:
        known_delays.extend(env.delays)
    if np.any(leak.values):
        known_delays.append(0.0)
    received_meta = {**meta, "background_subtracted": subtract_background,
                     "reference_delay_s": reference_delay_s, "reference_planes": "after Tx and Rx filters",
                     "tx_response": tx_filter[0] if np.all(tx_filter == tx_filter[0]) else tx_filter,
                     "rx_response": rx_filter[0] if np.all(rx_filter == rx_filter[0]) else rx_filter}
    received = FrequencyResponse(f, signal * gain, delays=np.asarray(known_delays) + reference_delay_s,
                                 warnings=tuple(warnings) + env.warnings, metadata=received_meta)
    return RadarResponse(target_echo, env, leak, received, np.array_equal(tx.position, rx.position))


def snapshots(scene, tx, rx, targets, frequencies_hz, times_s, **options):
    """Yield coherent stop-and-go snapshots, allowing time-dependent ports."""
    compiled = scene if isinstance(scene, CompiledScene) else compile_scene(scene)
    targets = (targets,) if isinstance(targets, PointTarget) else tuple(targets)
    for time in _times(times_s):
        transmitter = tx(time) if callable(tx) else tx
        receiver = rx(time) if callable(rx) else rx
        yield simulate(compiled, transmitter, receiver, targets, frequencies_hz, time_s=time, **options)


def array_channel(scene, transmitters, receivers, targets, frequencies_hz, *, times_s=(0,), **options):
    """Target-inclusive exact [snapshot, receiver, transmitter, frequency] measurements."""
    compiled = scene if isinstance(scene, CompiledScene) else compile_scene(scene)
    targets = (targets,) if isinstance(targets, PointTarget) else tuple(targets)
    times, f = _times(times_s), _frequencies(frequencies_hz)
    values = None
    for t, time in enumerate(times):
        txs, rxs = _ports(transmitters, time), _ports(receivers, time)
        if values is None:
            values = np.empty((len(times), len(rxs), len(txs), len(f)), complex)
        if values.shape[1:3] != (len(rxs), len(txs)):
            raise ValueError("Array size must be constant across snapshots")
        for r, rx in enumerate(rxs):
            for s, tx in enumerate(txs):
                values[t, r, s] = simulate(compiled, tx, rx, targets, f, time_s=time, **options).received.values
    return ArrayChannel(times, f, values, "matched_port",
                        metadata={"scene_hash": compiled.scene_hash, "model": "radar",
                                  "multipath": options.get("multipath", False), "leg_backend": compiled.backend})


def _digital_impulse(cir):
    """Undo the selected display scaling for a discrete linear convolution."""
    n = len(cir.samples)
    factors = {"peak": cir.window.sum() / n, "continuous": cir.sample_period_s,
               "energy": 1 / np.sqrt(n), "convolution": 1}
    return cir.samples * factors[cir.normalization]


def _waveform(signal):
    signal = _array(signal, complex, 1)
    if not signal.size or not np.any(signal):
        raise ValueError("Expected a nonzero complex waveform")
    return signal


@dataclass(frozen=True, slots=True, eq=False)
class PulseResponse:
    raw_time_s: np.ndarray
    raw: np.ndarray
    delay_s: np.ndarray
    matched: np.ndarray
    waveform_energy: float
    reference_hz: float


def pulse(cir, waveform, *, rx_filter=None, normalize=True):
    """Linear convolution at the CIR sample rate, followed by matched filtering.

    The match uses the supplied transmit waveform. Its known filter lag is
    removed from delay_s. The optional receive FIR adds its own physical
    delay. Normalization divides by the sum of squared waveform samples.
    """
    x = _waveform(waveform)
    raw = np.convolve(x, _digital_impulse(cir))
    if rx_filter is not None:
        raw = np.convolve(raw, _waveform(rx_filter))
    energy = float(np.vdot(x, x).real)
    matched = np.convolve(raw, x[::-1].conj())
    if normalize:
        matched /= energy
    dt = cir.sample_period_s
    t = cir.time_origin_s + dt * np.arange(len(raw))
    delay = cir.time_origin_s + dt * (np.arange(len(matched)) - len(x) + 1)
    return PulseResponse(_array(t, float), _array(raw, complex), _array(delay, float),
                         _array(matched, complex), energy, cir.reference_hz)


@dataclass(frozen=True, slots=True, eq=False)
class FMCWResponse:
    time_s: np.ndarray
    transmitted: np.ndarray
    received: np.ndarray
    dechirped: np.ndarray
    beat_hz: np.ndarray
    spectrum: np.ndarray
    slope_hz_per_s: float

    @property
    def delay_s(self):
        """Stationary-target beat-to-delay conversion, with signed beat bins."""
        return self.beat_hz / self.slope_hz_per_s


def fmcw(cir, slope_hz_per_s, duration_s, *, start_offset_hz=None, window="hann", nfft=None):
    """Single linear complex chirp, sampled at the CIR rate.

    A centered upchirp has phase -2π(f_start t + slope t²/2). The receiver
    multiplies by the conjugate transmit reference. A stationary delay τ
    gives a positive phase rate of slope × τ. Returns the overlap during
    transmission. Stop-and-go motion does not include intra-chirp Doppler.
    """
    if not np.isfinite([slope_hz_per_s, duration_s]).all() or slope_hz_per_s == 0 or duration_s <= 0:
        raise ValueError("Expected nonzero chirp slope and positive duration")
    dt = cir.sample_period_s
    count = int(round(duration_s / dt))
    n = count if nfft is None else operator.index(nfft)
    if count < 2 or n < count:
        raise ValueError("Chirp needs at least two samples and a full length transform")
    span = slope_hz_per_s * duration_s
    start = -span / 2 if start_offset_hz is None else float(start_offset_hz)
    if not np.isfinite(start) or max(abs(start), abs(start + span)) > 0.5 / dt:
        raise ValueError("Chirp exceeds the sampled Nyquist interval")
    t = np.arange(count) * dt

    def chirp(time):
        return np.exp(-2j * np.pi * (start * time + 0.5 * slope_hz_per_s * time**2))

    tx = chirp(t)
    # Convolution indices measure delay relative to the first sample. Evaluate
    # the waveform on a shifted time grid to include a nonzero CIR reference.
    shifted = t - cir.time_origin_s
    envelope = np.where((shifted >= 0) & (shifted < duration_s), chirp(shifted), 0)
    if cir.time_origin_s < 0:
        raise ValueError("FMCW requires a nonnegative CIR time origin")
    measured = np.convolve(_digital_impulse(cir), envelope)[:count]
    dechirped = measured * tx.conj()
    w = _window(window, count)
    beat = np.fft.fftshift(np.fft.fftfreq(n, dt))
    spectrum = np.fft.fftshift(np.fft.fft(w * dechirped, n)) / w.sum()
    return FMCWResponse(_array(t, float), _array(tx, complex), _array(measured, complex),
                        _array(dechirped, complex), _array(beat, float), _array(spectrum, complex), slope_hz_per_s)


@dataclass(frozen=True, slots=True, eq=False)
class RangeDoppler:
    delay_s: np.ndarray
    doppler_hz: np.ndarray
    values: np.ndarray


def range_doppler(records, times_s, *, window="hann", nfft=None):
    """Transform slow time across sampled CIRs or matched pulse responses.

    Input and output delay axes are identical. Positive Doppler denotes
    approach, hence the positive exponent in the slow-time transform.
    """
    records, times = tuple(records), _times(times_s)
    step = _spacing(times)
    n = len(times) if nfft is None else operator.index(nfft)
    if len(records) != len(times) or n < len(times):
        raise ValueError("Expected one record per snapshot and nfft >= snapshot count")
    first = records[0]
    for record in records[1:]:
        if type(first) is not type(record) or not np.array_equal(first.delay_s, record.delay_s):
            raise ValueError("Use identical record types and delay axes")
        if first.reference_hz != record.reference_hz:
            raise ValueError("Use the same carrier reference for all snapshots")
        if not isinstance(record, PulseResponse) and (
                first.normalization != record.normalization or not np.array_equal(first.window, record.window)
                or not np.array_equal(first.spectrum.frequencies_hz, record.spectrum.frequencies_hz)):
            raise ValueError("Use the same reference frequency, normalization and window")
    data = np.stack([r.matched if isinstance(r, PulseResponse) else r.samples for r in records])
    w = _window(window, len(times))
    values = np.fft.ifft(data * w[:, None], n=n, axis=0) * (n / w.sum())
    doppler = np.fft.fftshift(np.fft.fftfreq(n, step))
    return RangeDoppler(first.delay_s, _array(doppler, float),
                        _array(np.fft.fftshift(values, axes=0), complex))
