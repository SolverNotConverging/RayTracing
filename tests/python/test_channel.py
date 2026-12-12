"""Wideband, phase-sign, calibration and sampling gates for public Python APIs."""
import numpy as np
import pytest
import raytracing as rt
from raytracing import beam

C = rt.SPEED_OF_LIGHT
F = 10e9
ORIGIN = [0, 0, 0]


def tones(count=64):
    return F + (np.arange(count) - count // 2) * 1e6


@pytest.mark.parametrize("length", [31, 32])
@pytest.mark.parametrize("padding", [0, 1, 19])
def test_positive_delay_fft_and_fractional_reference(length, padding):
    f = tones(length)
    delay, start, reference = 121.53e-9, 10.27e-9, F + 127e3
    response = rt.FrequencyResponse(f, (1 + 2j) * np.exp(2j * np.pi * f * delay))
    cir = response.to_cir(reference, start, "hann", nfft=length + padding)
    direct = response.at_delays(cir.delay_s, reference_hz=reference, window="hann")
    np.testing.assert_allclose(cir.samples, direct, atol=1e-13)
    assert abs(cir.delay_s[np.argmax(abs(cir.samples))] - delay) <= cir.sample_period_s / 2
    np.testing.assert_allclose(response.group_delay_s(), delay, atol=1e-18)
    assert response.at_delays([delay], reference_hz=reference)[0] == pytest.approx(
        (1 + 2j) * np.exp(2j * np.pi * reference * delay))


def test_normalizations_group_delay_null_alias_and_nonuniform_tones():
    f = tones()
    delay = 5 / (len(f) * 1e6)
    x = np.exp(2j * np.pi * (f - F) * delay)
    response = rt.FrequencyResponse(f, x, delays=[delay])
    assert response.to_cir().samples[5] == pytest.approx(1.0)
    assert response.to_cir(normalization="continuous").samples[5] == pytest.approx(len(f) * 1e6)
    assert response.to_cir(normalization="convolution", nfft=2 * len(f)).samples[10] == pytest.approx(0.5)
    padded = response.to_cir(normalization="energy", nfft=2 * len(f))
    assert np.sum(abs(padded.samples)**2) == pytest.approx(np.sum(abs(x)**2))
    with pytest.raises(ValueError, match="periodic"):
        response.to_cir(alias="raise", pulse_support_s=1e-6)
    with pytest.warns(RuntimeWarning, match="periodic"):
        response.to_cir(time_origin_s=1e-6)
    x[30] = 0
    null = rt.FrequencyResponse(f, x)
    assert np.isnan(null.group_delay_s()[30])
    np.testing.assert_allclose(np.delete(null.group_delay_s(), 30), delay, atol=1e-19)
    sparse = [0, 3, 5, 6, 9]
    uneven = rt.FrequencyResponse(f[sparse], x[sparse])
    with pytest.raises(ValueError, match="uniform"):
        uneven.to_cir()
    assert uneven.at_delays([delay], reference_hz=F)[0] == pytest.approx(1)


def test_unresolved_summation_and_averaged_power_metrics():
    f = tones()
    dt = 1 / (len(f) * 1e6)
    first, second = 2 * dt, 6 * dt
    x = np.exp(2j * np.pi * (f - F) * first)
    y = np.exp(2j * np.pi * (f - F) * second)
    cancelled = rt.FrequencyResponse(f, x - x, contributions=[x, -x]).to_cir()
    assert not np.any(cancelled.power_delay_profile().power)
    assert np.isnan(cancelled.power_delay_profile().rms_delay_spread_s)
    a, b = (rt.FrequencyResponse(f, v).to_cir() for v in (x + y, x - y))
    profile = rt.average_pdp([a, b], relative_floor_db=-80)
    assert profile.realizations == 2
    assert profile.first_arrival_s == pytest.approx(first)
    assert profile.mean_delay_s == pytest.approx(4 * dt)
    assert profile.rms_delay_spread_s == pytest.approx(2 * dt)
    assert profile.excess_delay_s[6] == pytest.approx(4 * dt)
    assert profile.coherence_bandwidth_hz() == pytest.approx(5.375e6)
    assert not np.any(rt.average_pdp([a], noise_power=1.1).power)


def test_friis_prepared_paths_reprojection_and_archive(tmp_path):
    scene = rt.Scene()
    config = rt.SolverConfig(ray_count=1, max_reflections=0)
    compiled = rt.compile_scene(scene)
    scene.add(rt.Rectangle([1, 0, 0], [0, 1, 0], [0, 0, 1], 1, 1))
    tx, rx = rt.Transmitter(ORIGIN), rt.Receiver([2, 0, 0])
    paths = compiled.find_paths(tx.position, rx.position, config)
    f = tones(33)
    response = rt.evaluate(paths, tx, rx, f, threads=1)
    expected = C / (4 * np.pi * f * 2) * np.exp(2j * np.pi * f * 2 / C)
    np.testing.assert_allclose(response.values, expected, rtol=1e-10)
    np.testing.assert_allclose(response.received_power_w(3), 3 * abs(expected)**2, rtol=1e-10)
    assert response.path_table()[0]["length_m"] == pytest.approx(2)
    assert response.path_table()[0]["departure_azimuth_deg"] == 0
    assert response.kinds == ("direct",)
    assert response.fields.shape == (1, len(f), 3)
    with pytest.raises(ValueError):
        response.values.flags.writeable = True
    with pytest.raises(TypeError):
        response.metadata["tx"]["position"] = ORIGIN
    horizontal = rt.Receiver(rx.position, rt.Isotropic(rt.Polarization.HORIZONTAL))
    assert np.max(abs(rt.evaluate(paths, tx, horizontal, f).values)) < 1e-15
    with pytest.raises(ValueError):
        rt.evaluate(paths, tx, rt.Receiver([3, 0, 0]), f)
    blocked = rt.solve_channel(scene, tx, rx, f, config)
    assert blocked.contributions.shape == (0, len(f))
    assert not np.any(blocked.to_cir().samples)
    path = tmp_path / "link.npz"
    response.save(path)
    restored = rt.FrequencyResponse.load(path)
    assert restored.metadata == response.metadata
    np.testing.assert_array_equal(restored.values, response.values)
    np.testing.assert_array_equal(restored.vertices[0], response.vertices[0])
    np.testing.assert_array_equal(restored.fields, response.fields)


def test_sweep_matches_fresh_solves_and_frozen_is_distinct():
    scene = rt.Scene()
    scene.add(rt.Rectangle([2, 0, 0], [0, 1, 0], [0, 0, 1], 2, 2),
              rt.Material.dielectric(4 + 0.1j, conductivity=0.2))
    tx, rx = rt.Transmitter(ORIGIN, rt.ShortDipole()), rt.Receiver([1, 0.5, 0])
    config = rt.SolverConfig(frequency_hz=F, ray_count=1, max_reflections=1)
    f = np.array([9e9, F, 11e9])
    response = rt.solve_channel(scene, tx, rx, f, config, output="field", threads=2)
    fresh = []
    for hz in f:
        cfg = config.copy()
        cfg.frequency_hz = hz
        fresh.append(rt.solve(scene, tx, rx, cfg).impulse_response.frequency_response())
    np.testing.assert_allclose(response.values, fresh, rtol=1e-10)
    np.testing.assert_allclose(response.contributions.sum(axis=0), fresh, rtol=1e-10)
    assert config.frequency_hz == F
    assert response.units == "V/m"
    with pytest.raises(ValueError):
        response.received_power_w()
    taps = rt.solve(scene, tx, rx, config).impulse_response
    frozen = rt.frozen_channel(taps, f)
    assert rt.frozen_channel(taps, f, backend="auto").backend == "cpu"
    assert frozen.values[1] == pytest.approx(fresh[1])
    assert abs(frozen.values[2] - fresh[2]) > 0.01 * abs(fresh[2])
    np.testing.assert_allclose(frozen.values, [taps.frequency_response(hz - F) for hz in f])


def test_frozen_reduction_with_partial_cuda_blocks():
    rng = np.random.default_rng(420)
    delays = rng.uniform(0., 80e-9, 259)
    taps = rng.normal(size=259) + 1j * rng.normal(size=259)
    offsets = np.linspace(-4e9, 4e9, 131)
    ref = rt.frozen_response(delays, taps, offsets, "cpu", 1)
    np.testing.assert_array_equal(ref, rt.frozen_response(delays, taps, offsets, "cpu", 4))
    if rt.cuda_available():
        np.testing.assert_allclose(rt.frozen_response(delays, taps, offsets, "cuda"), ref, atol=1e-10, rtol=1e-12)


def test_two_ray_interference_and_reciprocal_geometry():
    scene = rt.Scene()
    scene.add(rt.Rectangle([1, 0, 0], [0, 1, 0], [0, 0, 1], 5, 1))
    start, end = [0, 0, 0], [0, 2, 0]
    lengths = np.array([2, np.sqrt(8)])
    f = (np.array([27, 27.5, 28]) * C) / np.ptp(lengths)
    ref = np.exp(2j * np.pi * np.outer(lengths / C, f)) / lengths[:, None]
    for a, b in ((start, end), (end, start)):
        h = rt.solve_channel(scene, rt.Transmitter(a), rt.Receiver(b), f, output="field",
                             ray_count=1, max_reflections=1)
        np.testing.assert_allclose(h.values, ref[0] - ref[1], atol=1e-9)
        assert abs(h.values[1]) > 4 * abs(h.values[0])


def test_beam_relaunch_and_complex_analyzer():
    f = tones(5)
    scene = beam.Scene()
    point = [0.01, 0.02, 1.2]
    analyzer = np.array([1, 1j, 0]) / np.sqrt(2)
    source = beam.GaussianBeam(polarization=analyzer)
    h = rt.beam_channel(scene, source, point, f, analyzer=analyzer)
    expected = [np.vdot(analyzer, beam.solve(scene, source, beam.SolverConfig(frequency_hz=hz)).field_at(point))
                for hz in f]
    np.testing.assert_allclose(h.values, expected)
    with pytest.raises(ValueError):
        rt.beam_channel(scene, source, point, f, analyzer=[1, 1, 0])


def test_coherent_aperture_sweep():
    f = tones(3)
    a, slope = 0.03, 0.2
    point = rt.Rectangle([0, 0, 1], [1, 0, 0], [0, 1, 0], a, a)
    direction = [slope, 0, np.sqrt(1 - slope**2)]
    wave = beam.PlaneWave(direction=direction, polarization=[0, 1, 0])
    h = rt.beam_channel(beam.Scene(), wave, point, f, analyzer=[0, 1, 0], aperture_order=12)
    expected = np.sinc(2 * f * slope * a / C) * np.exp(2j * np.pi * f * direction[2] / C)
    np.testing.assert_allclose(h.values, expected, rtol=1e-12)


def test_moving_exact_array_and_streamed_tones(tmp_path):
    f = tones(5)
    txs = [rt.Transmitter([x, 0, 0]) for x in (0, 0.01)]

    def rxs(time):
        return [rt.Receiver([2 + time, 0, 0])]

    array = rt.array_channel(rt.Scene(), txs, rxs, f, times_s=[0, 0.05], tone_block=2, ray_count=1)
    assert array.values.shape == (2, 1, 2, 5)
    expected = rt.solve_channel(rt.Scene(), txs[1], rxs(0.05)[0], f)
    np.testing.assert_allclose(array.link(1, 0, 1).values, expected.values)
    path = tmp_path / "array.npz"
    array.save(path)
    restored = rt.ArrayChannel.load(path)
    assert restored.metadata["axes"] == ("snapshot", "rx_port", "tx_port", "frequency_hz")
    assert restored.metadata["scene_hash"] == expected.metadata["scene_hash"]
    np.testing.assert_array_equal(restored.values, array.values)


def test_delayed_record_reference_and_archive_provenance(tmp_path):
    f = tones(21)
    delay = 1.75e-6
    h = np.exp(2j * np.pi * (f - F) * delay)
    response = rt.FrequencyResponse(f, h, contributions=h[None, :], delays=[delay])
    with pytest.raises(ValueError, match="periodic"):
        response.to_cir(alias="raise")
    ref = 1.5e-6
    np.testing.assert_allclose(response.group_delay_s(reference_delay_s=ref), delay, atol=1e-18)
    cir = response.to_cir(time_origin_s=ref, normalization="energy", nfft=42, window="blackman")
    filename = tmp_path / "record.npz"
    cir.save(filename)
    restored = rt.SampledCIR.load(filename)
    assert restored.normalization == "energy" and restored.time_origin_s == ref
    np.testing.assert_array_equal(restored.samples, cir.samples)
    np.testing.assert_array_equal(restored.window, cir.window)
    np.testing.assert_array_equal(restored.spectrum.values, h)
    assert len(restored.spectrum.metadata["native_sha256"]) == 64


def test_diffracted_archive_contains_geometry_and_config(tmp_path):
    scene = rt.Scene()
    scene.add(rt.Rectangle([1, 0, 0], [0, 1, 0], [0, 0, 1], 1, 1))
    compiled = rt.compile_scene(scene, threads=1, use_bvh=False)
    response = rt.solve_channel(compiled, rt.Transmitter(ORIGIN), rt.Receiver([2, 0, 0]),
                                tones(5), max_diffractions=1, max_reflections=0)
    assert not compiled.visible(ORIGIN, [2, 0, 0])
    assert len(compiled.edges) == len(response.path_ids) == 4
    path = tmp_path / "edges.npz"
    response.save(path)
    h = rt.FrequencyResponse.load(path)
    assert h.metadata == response.metadata
    assert h.metadata["config"]["max_diffractions"] == 1
    assert not h.metadata["use_bvh"] and h.metadata["threads"] == 1
    for row in h.path_table():
        event, = row["interactions"]
        assert event["kind"] == "diffraction" and event["edge"]["faces"] == (0,)


@pytest.mark.parametrize("f", [[], [0], [-1], [1, 1], [4, 3], [np.inf], [1, np.nan], [1 + 1j]])
def test_invalid_frequency_grids(f):
    with pytest.raises(ValueError):
        rt.FrequencyResponse(f, np.ones(len(f)))


def test_invalid_transform_inputs():
    h = rt.FrequencyResponse([1, 2, 3], [0, 0, 0])
    for args in ({"window": [1, 0]}, {"window": [0, 0, 0]}, {"window": [1, 2, np.inf]},
                 {"reference_hz": np.nan}, {"time_origin_s": np.inf}, {"nfft": 2}):
        with pytest.raises(ValueError):
            h.to_cir(**args)
    with pytest.raises(ValueError, match="Incompatible"):
        rt.average_pdp([h.to_cir(), h.to_cir(window="hann")])
    assert np.isnan(h.group_delay_s()).all()
