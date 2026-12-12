"""Regression cases for magnetic, weak-loss and numerically large antenna models."""
import math

import numpy as np
import pytest
import raytracing as rt
from raytracing import beam


F = 10e9


@pytest.mark.parametrize("eps", [4, 4 + 1e-10j, 4 + 0.02j])
@pytest.mark.parametrize("tm", [False, True])
def test_oblique_weak_loss_slab(eps, tm):
    c, thickness = np.sqrt(0.75), 0.02
    polarization = np.array([c, 0, -0.5]) if tm else np.array([0, 1, 0])
    scene = beam.Scene()
    scene.add_volume(rt.Box([0, 0, .5], [2, 2, .01]), rt.Material.dielectric(eps))
    source = beam.PlaneWave(direction=[.5, 0, c], polarization=polarization)
    cfg = beam.SolverConfig(frequency_hz=F, max_distance=3, max_interactions=36, min_power_fraction=0)
    simulation = beam.solve(scene, source, cfg)
    k = 2 * np.pi * F / rt.SPEED_OF_LIGHT
    q = np.sqrt(eps - 0.25)
    y = q / eps if tm else q
    r = (y - c) / (y + c)
    p = np.exp(1j * k * q * thickness)
    transmission = (1 - r*r) * p / (1 - (r*p)**2)
    expected = polarization * transmission * np.exp(1j * k * (.5*.57 + c*(1 - thickness)))
    np.testing.assert_allclose(simulation.field_at([.57, 0, 1]), expected, atol=2e-12, rtol=0)
    assert abs(simulation.power_balance()["interface_flux_residual"]) < 0.001 * simulation.launched_power


def test_magnetic_boundary_and_weak_loss_continuity():
    air = rt.Material.vacuum()
    magnetic = rt.Material.dielectric(1, mu=4)
    normal = rt.fresnel(air, magnetic, 1, F)
    assert normal.ts == pytest.approx(4 / 3, abs=1e-12)
    assert normal.tp == pytest.approx(normal.ts, abs=1e-12)
    for a, b in ((magnetic, air), (air, magnetic)):
        c = np.cos(np.deg2rad(15))
        ct = np.sqrt(1 - (a.index(F) / b.index(F))**2 * (1 - c*c))
        ratio = ct / c * a.impedance(F) / b.impedance(F)
        result = rt.fresnel(a, b, c, F)
        assert abs(result.rs)**2 + ratio * abs(result.ts)**2 == pytest.approx(1)
        assert abs(result.rp)**2 + ratio * abs(result.tp)**2 == pytest.approx(1)
    a = rt.fresnel(rt.Material.dielectric(4 + 1e-10j), air, c, F)
    b = rt.fresnel(rt.Material.dielectric(4), air, c, F)
    assert a.rs == pytest.approx(b.rs, abs=1e-9)
    assert a.rp == pytest.approx(b.rp, abs=1e-9)


def test_identical_media_cross_without_interaction():
    scene = beam.Scene()
    material = rt.Material.dielectric(1, name="paint label")
    assert material.equivalent(rt.Material.vacuum())
    scene.add_volume(rt.Box([0, 0, .5], [2, 2, .01]), material)
    cfg = beam.SolverConfig(frequency_hz=F, max_interactions=0)
    result = beam.solve(scene, beam.PlaneWave(), cfg)
    assert len(result.segments) == 1
    np.testing.assert_allclose(abs(result.field_at([0, 0, 1])[0]), 1)
    result.config.frequency_hz = 11e9
    result.scene.add_termination(rt.Box([0, 0, 1], [.1]*3), volume=True)
    assert result.impulse_response([0, 0, 1]).frequency_hz == F
    assert len(result.impulse_response([0, 0, 1]).taps) == 1


def test_beam_response_rejects_invalid_controls_even_when_empty():
    scene = beam.Scene()
    scene.add_termination(rt.Box([0, 0, 1], [.1]*3), volume=True)
    result = beam.solve(scene, beam.PlaneWave())
    for point in ([0, 0, 1], [0, 0, .5]):
        for tolerance in (-1, np.nan, np.inf):
            with pytest.raises(ValueError):
                result.impulse_response(point, delay_tolerance=tolerance)
        for analyzer in ([0, 0, 0], [2, 0, 0], [np.nan, 1, 0]):
            with pytest.raises(ValueError):
                result.impulse_response(point, analyzer=analyzer)


def test_aperture_power_and_calibration():
    width = 75 * rt.SPEED_OF_LIGHT / F
    model = rt.Antenna(rt.RectangularAperture(width, width))
    expected = 0.997825902 * width**2 / (2 * rt.FREE_SPACE_IMPEDANCE)
    assert model.reference_power(F) == pytest.approx(expected, rel=1e-7)
    model.rotate([2, 0, 1], 103)
    assert model.reference_power(F) == pytest.approx(expected, rel=1e-7)
    model.receive_calibration = np.inf
    with pytest.raises(ValueError):
        model.validate(F)


def test_reciprocal_isotropic_port_phase():
    a = rt.Isotropic(amplitude=2j)
    b = rt.Isotropic(amplitude=-3)
    left, right = [0, 0, 0], [2, 0, 0]
    ab = rt.solve_channel(rt.Scene(), rt.Transmitter(left, a), rt.Receiver(right, b), [F])
    ba = rt.solve_channel(rt.Scene(), rt.Transmitter(right, b), rt.Receiver(left, a), [F])
    assert ab.values[0] == pytest.approx(ba.values[0], abs=1e-13)


@pytest.mark.parametrize("text", [
    "0 180 1\n0 360 3\n",
    "0 180 3\n0 360 1\n",
    "0 180 2.5\n0 360 2\n",
    "0 180 -2\n0 360 2\n",
    "180 0 2\n0 360 2\n" + "1 0 0 0\n" * 4,
    "0 180 2\n0 360 2\n" + "nan 0 0 0\n" * 4,
])
def test_reject_bad_pattern_dimensions_or_samples(tmp_path, text):
    path = tmp_path / "bad.ffd"
    path.write_text(text)
    with pytest.raises(ValueError):
        rt.load_farfield(path)


def test_cst_rejects_inconsistent_angular_blocks(tmp_path):
    header = "3.0 Farfield 2 0 0 0 0 0 1 1 0 0 1 1 1 1e9 1 1 1 2e9\n"
    block = "2 2\n0 0 1 0 0 0\n0 180 1 0 0 0\n180 0 1 0 0 0\n180 180 1 0 0 0\n"
    path = tmp_path / "bad.ffs"
    path.write_text(header + block + block.replace("180 180", "180 170"))
    with pytest.raises(ValueError, match="angular grid"):
        rt.load_farfield(path)


def test_sampling_batch_and_aperture_against_separable_gaussian():
    beam_radius = .1
    scene = beam.Scene()
    source = beam.GaussianBeam(waist_radius=beam_radius)
    result = beam.solve(scene, source, beam.SolverConfig(frequency_hz=F))
    points = np.zeros((257, 3))
    points[:, 2] = np.linspace(0, 1.5, len(points))
    points[:, 0] = np.sin(points[:, 2]) * .05
    expected_grid = [result.field_at(p) for p in points]
    for threads in (0, 1, 4):
        np.testing.assert_array_equal(result.fields_at(points, threads), expected_grid)
    with pytest.raises(ValueError):
        result.fields_at(points, -1)
    points[-1, 2] = np.nan
    with pytest.raises(ValueError):
        result.fields_at(points, 3)

    a, b = .3, .2
    rect = rt.Rectangle([0, 0, 0], [1, 0, 0], [0, 1, 0], a, b)
    expected = np.sqrt(4 * rt.FREE_SPACE_IMPEDANCE / (np.pi * beam_radius**2))
    for halfwidth in (a, b):
        expected *= math.erf(halfwidth / beam_radius) * math.sqrt(math.pi) * beam_radius / (2 * halfwidth)
    errors = [abs(result.aperture_response(rect, order=n) / expected - 1) for n in (4, 8, 16, 32)]
    assert all(x > y for x, y in zip(errors, errors[1:]))
    assert errors[-1] < 1e-12
    np.testing.assert_allclose(result.aperture_field(rect, 32, 4), [expected, 0, 0], rtol=1e-12)
    assert result.aperture_response(rect, [1j, 0, 0], 32) == pytest.approx(-1j * expected, rel=1e-12)
    with pytest.raises(ValueError):
        result.aperture_field(rect, order=0)


def test_compiled_sheet_seams_and_priority():
    scene = beam.Scene()
    a, b, c, d = [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]
    scene.add_surface(rt.Triangle(a, b, c), rt.Material.pec())
    scene.add_surface(rt.Triangle(a, c, d), rt.Material.pec())
    compiled = scene.compiled()
    scene.add_surface(rt.Triangle(a, b, c), rt.Material.conductor(1e7))
    with pytest.raises(ValueError, match="Overlapping"):
        scene.compiled()
    result = beam.solve(compiled, beam.PlaneWave(), beam.SolverConfig(frequency_hz=F))
    assert len(result.segments) == 2
    np.testing.assert_allclose(result.segments[-1].state.direction, [0, 0, -1])

    # A sheet on a volume face wins. Identical geometry with dissimilar
    # materials is permitted here because only one object is a sheet.
    compiled.add_volume(rt.Box([0, 0, 1.1], [1, 1, .1]), rt.Material.dielectric(4))
    result = beam.solve(compiled, beam.PlaneWave(), beam.SolverConfig(frequency_hz=F))
    assert len(result.segments) == 2
    assert result.segments[-1].state.region == -1
