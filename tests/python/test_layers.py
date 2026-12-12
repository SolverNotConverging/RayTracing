"""Independent checks for infinite-plane and finite-link layer transmission."""
import numpy as np
import pytest
import raytracing as rt
from raytracing import layers


F = 10e9
C = rt.SPEED_OF_LIGHT


def stack_of(*specs, width=2):
    front = rt.Rectangle([.4, 0, 0], [0, 1, 0], [0, 0, 1], width, 2)
    return layers.Stack(front, [layers.Layer(d, rt.Material.dielectric(eps)) for d, eps in specs])


def test_normal_internal_echo_amplitudes_and_delays():
    stack = stack_of((.1, 4))
    start, end = [0, 0, 0], [1, 0, 0]
    paths = stack.paths(start, end, F, max_internal_reflections=6)
    assert [p.internal_reflections for p in paths] == [0, 2, 4, 6]
    for i, path in enumerate(paths):
        length = 1.1 + .4 * i
        assert path.delay * C == pytest.approx(length, abs=1e-12)
        # The Jacobian on axis uses d/n. Optical path instead uses d*n.
        assert path.spreading == pytest.approx(1 / (.95 + .1 * i))
        field = 8/9 * (1/9)**i * np.exp(2j*np.pi*F*length/C) * path.spreading
        assert path.s == pytest.approx(field, abs=1e-12)
        assert path.p == pytest.approx(field, abs=1e-12)
        np.testing.assert_allclose(path.field([0, 1, 0]), [0, field, 0], atol=1e-12)
    tx, rx = rt.Transmitter(start), rt.Receiver(end)
    tones = np.linspace(F, F+1e9, 64)
    transfer = layers.frequency_response(stack, tx, rx, tones, max_internal_reflections=6)
    np.testing.assert_allclose(transfer.contributions.sum(axis=0), transfer.values)
    assert transfer.fields.shape == (4, len(tones), 3)
    assert transfer.metadata["internal_reflections"] == (0, 2, 4, 6)
    assert transfer.metadata["stack"]["layers"][0]["thickness"] == .1
    assert len(transfer.metadata["scene_hash"]) == 64
    np.testing.assert_allclose(transfer.delays, [p.delay for p in paths])
    assert transfer.values[0] == pytest.approx(sum(p.s for p in paths) * C / (4*np.pi*F))
    field_response = layers.frequency_response(stack, tx, rx, tones, max_internal_reflections=6, output="field")
    np.testing.assert_allclose(transfer.values, field_response.values * C / (4*np.pi*tones))


def test_refraction_clipping_and_reverse_links():
    stack = stack_of((.1, 4), (.08, 2.25))
    start, end = [0, 0, 0], [1, .6, 0]
    paths = stack.paths(start, end, F, 2)
    reverse = stack.paths(end, start, F, 2)
    assert len(paths) == len(reverse) == 4
    assert paths[0].regions == [-1, 0, 1, -1]
    for a, b in zip(paths, reverse):
        np.testing.assert_allclose(a.vertices, b.vertices[::-1], atol=1e-12)
        assert a.s == pytest.approx(b.s)
        assert a.p == pytest.approx(b.p)
        directions = np.diff(a.vertices, axis=0)
        sine = directions[:, 1] / np.linalg.norm(directions, axis=1)
        index = np.array([2., 1.5, 1.])[a.regions]
        np.testing.assert_allclose(sine * index, a.direction[1], atol=1e-12)
    narrow = stack_of((.1, 4), width=.01)
    assert not narrow.paths(start, end, F)
    with pytest.raises(ValueError):
        stack.paths(start, [.1, 0, 0], F)


def test_vacuum_stack_is_transparent():
    start, end = [0, 0, 0], np.array([1, .8, .4])
    path, = stack_of((.05, 1), (.1, 1)).paths(start, end, F, 6)
    distance = np.linalg.norm(end)
    assert path.spreading == pytest.approx(1 / distance, abs=1e-12)
    assert path.delay * C == pytest.approx(distance, abs=1e-12)
    assert path.s == pytest.approx(np.exp(2j*np.pi*F*distance/C) / distance)


@pytest.mark.parametrize("eps", [4, 4+.02j, 4+2j])
@pytest.mark.parametrize("angle", [0, 30, 70])
def test_infinite_slab_fabry_perot(eps, angle):
    c = np.cos(np.deg2rad(angle))
    d = .013
    result = stack_of((d, eps)).plane_wave(c, F)
    q = np.sqrt(eps - (1-c*c))
    p = np.exp(2j * np.pi * F * q * d / C)
    for y, r_actual, t_actual in ((q, result.rs, result.ts), (q/eps, result.rp, result.tp)):
        r = (c-y)/(c+y)
        assert r_actual == pytest.approx(r * (1-p*p) / (1-r*r*p*p), abs=1e-12)
        assert t_actual == pytest.approx((1-r*r) * p / (1-r*r*p*p), abs=1e-12)
        assert abs(r_actual)**2 + abs(t_actual)**2 <= 1 + 1e-12


def test_multilayer_passivity_evanescence_and_large_attenuation():
    stack = stack_of((.01, 4), (.007, 1.1), (.003, 2.25))
    for c in (.1, .7, 1.):
        coeff = stack.plane_wave(c, F)
        assert abs(coeff.rs)**2 + abs(coeff.ts)**2 == pytest.approx(1)
        assert abs(coeff.rp)**2 + abs(coeff.tp)**2 == pytest.approx(1)
    # Air gap embedded in glass. Include the exact critical cosine.
    gap = layers.Stack(stack.front, [layers.Layer(.01, rt.Material.vacuum())], rt.Material.dielectric(4))
    for c in (.5, np.sqrt(.75), .9):
        coeff = gap.plane_wave(c, F)
        assert abs(coeff.rs)**2 + abs(coeff.ts)**2 == pytest.approx(1)
        assert abs(coeff.rp)**2 + abs(coeff.tp)**2 == pytest.approx(1)
    thick = stack_of((1e3, 2 + .5j)).plane_wave(.8, F)
    assert thick.ts == thick.tp == 0
    assert abs(thick.rs) < 1 and abs(thick.rp) < 1


def test_tabulated_permittivity_and_frequency_bounds():
    medium = rt.Material.tabulated([9e9, 11e9], [3+.01j, 5+.03j])
    assert medium.permittivity(F) == pytest.approx(4+.02j)
    with pytest.raises(IndexError):
        medium.index(12e9)
    for frequencies, epsilon in (([F, F], [3, 4]), ([F], [1]), ([F, 2*F], [4, 3-.1j])):
        with pytest.raises(ValueError):
            rt.Material.tabulated(frequencies, epsilon)
    stack = layers.Stack(stack_of((.01, 4)).front, [layers.Layer(.01, medium)])
    for f, eps in ((9e9, 3+.01j), (10e9, 4+.02j), (11e9, 5+.03j)):
        expected = stack_of((.01, eps)).plane_wave(.8, f)
        assert stack.plane_wave(.8, f).ts == pytest.approx(expected.ts)


def test_frequency_dependent_clipping_retains_only_unambiguous_provenance():
    # A larger index shifts the last crossing toward the centre of the plate.
    medium = rt.Material.tabulated([9e9, 11e9], [1, 9])
    stack = layers.Stack(stack_of((.1, 1), width=.485).front, [layers.Layer(.1, medium)])
    tx, rx = rt.Transmitter([0, 0, 0]), rt.Receiver([1, 1, 0])
    transfer = layers.frequency_response(stack, tx, rx, [9e9, 11e9])
    assert transfer.values[0] == 0 and abs(transfer.values[1]) > 0
    assert transfer.contributions is None and transfer.warnings
