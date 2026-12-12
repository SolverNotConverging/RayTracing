"""Whole-path PEC diffraction, visibility, reciprocity and sweep tests."""
from functools import lru_cache

import numpy as np
import pytest
import raytracing as rt


def screen():
    s = rt.Scene()
    s.add(rt.Rectangle([0, 4, 0], [0, 1, 0], [0, 0, 1], 4, 6))
    return s


def test_only_physical_edges_and_finite_roots():
    s = rt.Scene()
    a, b, c, d = [0, 0, -2], [0, 1, -2], [0, 1, 2], [0, 0, 2]
    s.add(rt.Triangle(a, b, c))
    s.add(rt.Triangle(a, c, d))
    assert len(rt.compile_scene(s).native.edges) == 4
    s.add(rt.Rectangle([1, 0, 0], [1, 0, 0], [0, 0, 1], 1, 2))
    wedge = next(e for e in rt.compile_scene(s).native.edges if len(e.faces) == 2)
    assert wedge.exterior_angle == pytest.approx(1.5 * np.pi)
    assert rt.stationary_edge_path(wedge, [-1, 1, 4], [-1, -1, 5]) is None
    assert rt.stationary_edge_path(wedge, [1, 1, 0], [1, -1, 0]) is None
    assert rt.stationary_edge_path(wedge, [-1, 1, 0], [1, -1, 0]) is not None


def test_mixed_path_reciprocity_and_unfolding():
    s = screen()
    s.add(rt.Rectangle([0, 0, -1], [1, 0, 0], [0, 1, 0], 4, 4))
    # Different heights keep the unfolded reflection off the edge itself.
    # Only one image produces a visible path, reversing the ports reverses it.
    a, b = [-1, 0.5, 0], [1, 0.5, 0.5]
    f = np.linspace(9.8e9, 10.2e9, 19)
    def solve(x, y):
        return rt.solve_channel(s, rt.Transmitter(x), rt.Receiver(y), f, max_distance=4,
                                max_reflections=1, max_diffractions=1, mixed_diffraction=True)
    r = solve(a, b)
    reverse = solve(b, a)
    assert len(r.vertices) == 2
    np.testing.assert_allclose(np.sort(r.delays) * rt.SPEED_OF_LIGHT,
                               [np.sqrt(5.25), np.sqrt(11.25)], rtol=1e-12)
    assert any(p.diffraction.before is not None for p in r.result.paths)
    assert any(p.diffraction.after is not None for p in reverse.result.paths)
    assert all(p.refinement is None and p.spreading is None for p in r.result.paths)
    kinds = lambda link: [[event["kind"] for event in row] for row in link.metadata["interactions"]]
    assert ["reflection", "diffraction"] in kinds(r)
    assert ["diffraction", "reflection"] in kinds(reverse)
    np.testing.assert_allclose(r.values, reverse.values, rtol=2e-10, atol=1e-15)
    np.testing.assert_allclose(r.contributions.sum(axis=0), r.values, atol=1e-15)


def test_shadow_boundary_continuity():
    s = screen()
    tx = rt.Transmitter([-1, .5, 0])
    cfg = rt.SolverConfig(frequency_hz=10e9, max_reflections=0, max_diffractions=1, max_distance=4)
    def link(y):
        return rt.solve(s, tx, rt.Receiver([1, y, 0]), cfg).impulse_response.frequency_response()
    value = link(-.5)
    assert 0.1 < abs(value) < 0.3
    for side in (-1, 1):
        assert abs(link(-.5 + side * 1e-7) - value) < 5e-6


def test_wideband_tabulated_background_and_cpu_cuda():
    scene = screen()
    tx, rx = rt.Transmitter([-1, .2, 0]), rt.Receiver([1, -.4, .1])
    f = np.linspace(9e9, 11e9, 131)
    medium = rt.Material.tabulated([9e9, 11e9], [1, 1.44])
    cfg = rt.SolverConfig(max_reflections=1, max_diffractions=1, background=medium)
    c = rt.solve_channel(scene, tx, rx, f, cfg, output="field")
    for i in (0, 53, 130):
        cfg.frequency_hz = f[i]
        fresh = rt.solve(scene, tx, rx, cfg)
        np.testing.assert_allclose(c.values[i], fresh.impulse_response.frequency_response(), rtol=1e-10)
    if rt.cuda_available():
        gpu = rt.solve_channel(scene, tx, rx, f, cfg, output="field", backend="cuda")
        assert gpu.backend == "cuda"
        for name in ("values", "contributions", "fields"):
            np.testing.assert_allclose(getattr(gpu, name), getattr(c, name), rtol=1e-11, atol=1e-13)
    else:
        with pytest.raises(RuntimeError, match="CUDA"):
            rt.solve_channel(scene, tx, rx, f, cfg, backend="cuda")


@lru_cache(maxsize=2)
def _legendre_rule(order):
    return np.polynomial.legendre.leggauss(order)


def _scalar_point_wedge(n, phi, order):
    """Independent 3D scalar wedge Green function, diffracted part only.

    Fourier transform of the Biot–Tolstoy impulse, normalized to exp(ikR)/R.
    Each periodic Green function uses a pair of angular terms. Subtract the
    image for Dirichlet and add it for Neumann. Tilt the contour into Im u>0
    for decay. The test angles avoid poles at the start of the contour.
    """
    x, w = _legendre_rule(order)
    s = 2 * (x + 1)
    u = s + 0.8j * np.tanh(s)
    jac = 2 * (1 + 0.8j / np.cosh(s)**2)
    r, rho, dz = 1.75, 1.2, 1.6
    distance = np.sqrt(r*r + rho*rho + dz*dz + 2*r*rho*np.cosh(u))
    kernel = -w * jac * np.exp(180j * distance) / (2*np.pi*n * distance)

    def periodic(delta):
        return sum(kernel @ (np.sin(a) / (np.cosh(u/n) - np.cos(a)))
                   for a in ((np.pi + delta)/n, (np.pi - delta)/n))

    direct = periodic(phi - 0.65)
    image = periodic(phi + 0.65)
    return np.array([direct - image, direct + image])


@pytest.mark.parametrize("n", [1.5, 2.0])
def test_oblique_point_source_wedge(n):
    """Compare both scalar boundary conditions at finite range and skew incidence."""
    length = np.hypot(1.75 + 1.2, 1.6)
    sin_beta = (1.75 + 1.2) / length
    a, b = 1.75 / sin_beta, 1.2 / sin_beta
    for phi in (1., np.pi - 0.65 - .08, np.pi - 0.65 + .08,
                np.pi + 0.65 - .08, np.pi + 0.65 + .08, 4.2):
        reference = _scalar_point_wedge(n, phi, 128)
        np.testing.assert_allclose(reference, _scalar_point_wedge(n, phi, 192), atol=1e-12, rtol=0)
        d = rt.pec_diffraction(180., a*b/length, sin_beta, n*np.pi, .65, phi)
        field = np.array([d.soft, d.hard]) * np.exp(180j*length) / np.sqrt(a*b*length)
        np.testing.assert_allclose(field, reference, rtol=0.002, atol=1e-12)
