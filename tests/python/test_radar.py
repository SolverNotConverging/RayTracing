"""Independent range, polarization, scattering, waveform and slow-time checks."""
import numpy as np
import pytest
import raytracing as rt
from raytracing import radar

C, F = rt.SPEED_OF_LIGHT, 10e9
TX, RX = rt.Transmitter([0, 0, 0]), rt.Receiver([0, 0, 0])
TONES = F + (np.arange(17) - 8) * 1e6


def test_complex_monostatic_radar_equation_and_range_law():
    phase, sigma = 0.3, 2.4

    def solve(distance):
        target = radar.PointTarget.from_rcs([distance, 0, 0], sigma, phase_rad=phase, target_id="ball")
        return radar.simulate(rt.Scene(), TX, RX, target, TONES)

    at3, at6 = solve(3), solve(6)
    expected_power = (C / TONES)**2 * sigma / ((4 * np.pi)**3 * 3**4)
    expected = np.sqrt(expected_power) * np.exp(1j * (2 * np.pi * TONES * 6 / C + phase))
    assert at3.monostatic and at3.target.path_ids == ("ball",)
    np.testing.assert_allclose(at3.target.values, expected, rtol=1e-11)
    np.testing.assert_allclose(at3.received.received_power_w(), expected_power, rtol=1e-11)
    np.testing.assert_allclose(at6.target.received_power_w(), expected_power / 16, rtol=1e-11)
    assert at3.ranges_m()[0] == pytest.approx(3)
    assert at6.target.delays[0] == pytest.approx(12 / C)
    with pytest.raises(TypeError):
        radar.PointTarget.from_rcs([1, 0, 0], 1)


def test_bistatic_matrix_and_visibility():
    rx = rt.Receiver([3, 4, 0])
    target = radar.PointTarget([3, 0, 0], [[0, 0], [1j, 0]])
    null = radar.simulate(rt.Scene(), TX, rx, target, TONES)
    assert np.max(abs(null.target.values)) < 1e-15
    horizontal = rt.Receiver(rx.position, rt.Isotropic(rt.Polarization.HORIZONTAL))
    cross = radar.simulate(rt.Scene(), TX, horizontal, target, TONES)
    assert cross.path_lengths_m()[0] == pytest.approx(7)
    with pytest.raises(ValueError, match="Bistatic"):
        cross.ranges_m()
    np.testing.assert_allclose(abs(cross.target.values), C / (4 * np.pi * TONES * 3 * 4))
    for center, axes in (([1, 0, 0], [0, 1, 0]), ([3, 2, 0], [1, 0, 0])):
        scene = rt.Scene()
        scene.add(rt.Rectangle(center, axes, [0, 0, 1], 0.5, 0.5))
        blocked = radar.simulate(scene, TX, horizontal, target, TONES)
        assert blocked.target.metadata["blocked"] == ("0",)
        assert not blocked.target.values.any()


def test_background_subtraction_filter_and_reference_delay():
    leak, bg = 1 - 3j, np.arange(len(TONES)) * 1j
    options = dict(tx_response=2, rx_response=lambda f: 1j * f / F, leakage=leak,
                   background=bg, reference_delay_s=1e-9)
    response = radar.simulate(rt.Scene(), TX, RX, [], TONES, **options)
    gain = 2j * TONES / F * np.exp(2j * np.pi * TONES * 1e-9)
    np.testing.assert_allclose(response.received.values, gain * (leak + bg))
    subtracted = radar.simulate(rt.Scene(), TX, RX, [], TONES, subtract_background=True, **options)
    np.testing.assert_allclose(subtracted.received.values, gain * leak)
    np.testing.assert_allclose(subtracted.background.values, bg)
    rx = rt.Receiver([1, 0, 0])
    direct = radar.simulate(rt.Scene(), TX, rx, [], TONES, background=True)
    np.testing.assert_allclose(direct.received.values, rt.solve_channel(rt.Scene(), TX, rx, TONES).values)


def test_exact_two_target_cancellation_and_mimo():
    opposite = [radar.PointTarget([2, 0, 0], 1), radar.PointTarget([2, 0, 0], -1)]
    summed = radar.simulate(rt.Scene(), TX, RX, opposite, TONES)
    assert summed.target.contributions.shape == (2, len(TONES))
    assert not np.any(summed.received.values)
    rx = rt.Receiver([0, 0.3, 0])
    a = radar.array_channel(rt.Scene(), [TX], [RX, rx], opposite[:1], TONES)
    assert a.values.shape == (1, 2, 1, len(TONES))
    expected = radar.simulate(rt.Scene(), TX, rx, opposite[0], TONES)
    np.testing.assert_allclose(a.values[0, 1, 0], expected.received.values)


def _cir(indices, levels, n=256, dt=1e-9):
    f = F + (np.arange(n) - n // 2) / (n * dt)
    response = np.exp(2j * np.pi * np.outer(f - F, np.array(indices) * dt)) @ levels
    return rt.FrequencyResponse(f, response).to_cir(normalization="convolution")


def test_linear_matched_filter_two_arrivals_and_lag():
    x = np.array([1, 1j, 1, -1j, 1])
    pulse = radar.pulse(_cir([24, 250], [1, 0.7j]), x)
    assert pulse.waveform_energy == pytest.approx(5)
    np.testing.assert_allclose(pulse.raw[24:29], x, atol=1e-13)
    np.testing.assert_allclose(pulse.raw[250:255], 0.7j * x, atol=1e-13)
    assert len(pulse.matched) == 256 + 2 * (len(x) - 1)
    for lag, amplitude in [(24, 1), (250, 0.7j)]:
        index = np.argmin(abs(pulse.delay_s - lag * 1e-9))
        assert pulse.matched[index] == pytest.approx(amplitude)
    expected = np.correlate(x, x, mode="full") / 5
    np.testing.assert_allclose(pulse.matched[24:33], expected, atol=1e-13)
    fractional = radar.pulse(_cir([15.25], [1]), [1])
    assert fractional.delay_s[np.argmax(abs(fractional.matched))] == pytest.approx(15e-9)


@pytest.mark.parametrize("direction", [1, -1])
def test_sampled_chirp_beat_sign(direction):
    delay, slope = 32e-9, direction * 0.5e9 / 256e-9
    result = radar.fmcw(_cir([32], [1]), slope, 256e-9)
    peak = np.argmax(abs(result.spectrum))
    assert result.beat_hz[peak] == pytest.approx(slope * delay)
    assert result.delay_s[peak] == pytest.approx(delay)
    np.testing.assert_allclose(result.received[32:], result.transmitted[:-32], atol=1e-12)


@pytest.mark.parametrize("direction", [1, -1])
def test_signed_doppler_without_double_phase(direction):
    times = np.arange(16) * 1e-3
    offset = direction * 125.0
    speed = -offset * C / (2 * F)
    target = radar.PointTarget([3, 0, 0], 1, velocity_m_per_s=[speed, 0, 0], target_id="moving")
    measurements = list(radar.snapshots(rt.Scene(), TX, RX, target, TONES, times))
    assert all(m.target.path_ids == ("moving",) for m in measurements)
    h = np.array([m.target.values[len(TONES) // 2] for m in measurements])
    np.testing.assert_allclose(np.diff(np.unwrap(np.angle(h))) / (2 * np.pi * 1e-3), -offset, rtol=1e-9)
    result = radar.range_doppler([m.target.to_cir() for m in measurements], times)
    peak = np.argmax(np.max(abs(result.values), axis=1))
    assert result.doppler_hz[peak] == pytest.approx(offset)


@pytest.mark.parametrize("x", [0.1, 1, 3, 10, 25])
def test_sphere_against_independent_mie_coefficients(x):
    # IEEE TC9 problem 5.2.3.1, conjugated for outgoing first-kind Hankel waves.
    # Compute j_n from a Legendre integral, y_n from the real recurrence.
    radius = 0.01
    f = C * x / (2 * np.pi * radius)
    t, w = np.polynomial.legendre.leggauss(128)
    p = np.polynomial.legendre.legvander(t, 64)
    j = ((w * np.exp(1j * x * t)) @ p / (2 * 1j**np.arange(65))).real
    y = [-np.cos(x) / x, -np.cos(x) / x**2 - np.sin(x) / x]
    for n in range(1, 64):
        y.append((2 * n + 1) * y[-1] / x - y[-2])
    h = j + 1j * np.array(y)
    n = np.arange(1, 65)
    a = j[1:] / h[1:]
    b = (x * j[:-1] - n * j[1:]) / (x * h[:-1] - n * h[1:])
    series = np.sum((-1)**n * (2 * n + 1) * (a - b))
    model = radar.pec_sphere([10, 0, 0], radius)
    d = np.array([1, 0, 0])
    amplitude = model.scattering_m(f, d, -d)
    assert amplitude == pytest.approx(1j * radius * series / (2 * x), rel=1e-9)
    assert 4 * np.pi * abs(amplitude)**2 == pytest.approx(np.pi * radius**2 * abs(series / x)**2)


def test_plate_complex_aperture_integral():
    width, height = 0.3, 0.2
    u, v = np.array([0, 1, 0]), np.array([0, 0, 1])
    model = radar.pec_plate([100, 0, 0], width, height, u, v)
    x, weights = np.polynomial.legendre.leggauss(80)
    for theta in (0, 0.12, 0.3):
        incoming = np.array([np.cos(theta), np.sin(theta), 0.0])
        aperture = weights @ np.exp(2j * np.pi * F * width * np.sin(theta) * x / C) / 2
        expected = 1j * width * height * np.cos(theta) * F / C * aperture
        assert model.scattering_m(F, incoming, -incoming) == pytest.approx(expected)


def test_reciprocal_target_legs_reproduce_full_polarimetric_direct_field():
    rx = rt.Receiver([1, 2, 0.25], rt.Isotropic(rt.Polarization.RIGHT_CIRCULAR))
    target = radar.PointTarget([3, 0.5, 0.1], [[1j, 0.2], [0.3j, 0.8]], up=[0.2, 0.5, 1])
    direct = radar.simulate(rt.Scene(), TX, rx, target, TONES)
    paired = radar.simulate(rt.Scene(), TX, rx, target, TONES, multipath=True)
    np.testing.assert_allclose(paired.target.fields, direct.target.fields, rtol=1e-10)
    np.testing.assert_allclose(paired.target.values, direct.target.values, rtol=1e-10)


def test_target_between_port_and_plane_retains_both_equal_delay_paths(tmp_path):
    scene = rt.Scene()
    scene.add(rt.Rectangle([4, 0, 0], [0, 1, 0], [0, 0, 1], 1, 1))
    target = radar.PointTarget([2, 0, 0], 1j, target_id="bead")
    echo = radar.simulate(scene, TX, RX, target, TONES, multipath=True,
                          target_config=rt.SolverConfig(max_reflections=1, ray_count=1))
    # Each leg has the point source and its negative PEC image.
    k = 2 * np.pi * TONES / C
    one_way = np.exp(2j * k) / 2 - np.exp(6j * k) / 6
    expected = 1j * C / (4 * np.pi * TONES) * one_way**2
    np.testing.assert_allclose(echo.target.values, expected, rtol=1e-10)
    np.testing.assert_allclose(np.sort(echo.path_lengths_m()), [4, 8, 8, 12])
    assert len(set(echo.target.path_ids)) == 4
    filename = tmp_path / "target.npz"
    echo.target.save(filename)
    restored = rt.FrequencyResponse.load(filename)
    assert restored.path_ids == echo.target.path_ids
    np.testing.assert_array_equal(restored.contributions, echo.target.contributions)
    for vertices, expected_vertices in zip(restored.vertices, echo.target.vertices):
        np.testing.assert_array_equal(vertices, expected_vertices)


def test_reciprocal_edge_legs_behind_screen():
    scene = rt.Scene()
    scene.add(rt.Rectangle([1, 0, 0], [0, 1, 0], [0, 0, 1], 0.5, 0.5))
    target = radar.PointTarget([2, 0, 0], [[1, 0], [0, 0]])
    cfg = rt.SolverConfig(max_reflections=0, max_diffractions=1)
    assert not radar.simulate(scene, TX, RX, target, TONES).target.values.any()
    paired = radar.simulate(scene, TX, RX, target, TONES, multipath=True, target_config=cfg)
    # Vertical-to-vertical target. The reciprocal leg has the same transfer
    # as the incident field projected onto the local vertical at each ray.
    leg = rt.solve_channel(scene, TX, rt.Receiver(target.position), TONES, config=cfg, output="field")
    assert len(leg.path_ids) == 4 and set(leg.kinds) == {"diffraction"}
    assert len(set(paired.target.path_ids)) == 16
    assert np.max(abs(leg.values)) > 0
    np.testing.assert_allclose(paired.target.values, leg.values**2 * C / (4 * np.pi * TONES), rtol=1e-10)
    np.testing.assert_allclose(paired.path_lengths_m(), 2 * np.sqrt(5))
