"""Exercise plot data and units, including empty and singular results."""
import numpy as np
import pytest

import raytracing as rt

mpl = pytest.importorskip("matplotlib")
mpl.use("Agg")
from matplotlib import pyplot as plt


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def test_empty_and_plot_data():
    s = rt.Scene()
    s.add(rt.Rectangle([1, 0, 0], [0, 1, 0], [0, 0, 1], 3, 3))
    tx, rx = rt.Transmitter([0, 0, 0]), rt.Receiver([2, 0, 0])
    empty = rt.solve(s, tx, rx, rt.SolverConfig(max_reflections=0))
    assert "No contributing paths" in rt.plot_impulse_response(empty.impulse_response).axes[0].texts[0].get_text()
    f = 10e9 + np.arange(64) * 1e6
    channel = rt.solve_channel(rt.Scene(), tx, rx, f)
    fig = rt.plot_channel(channel)
    np.testing.assert_allclose(fig.axes[0].lines[0].get_ydata(), 20 * np.log10(abs(channel.values)))
    np.testing.assert_allclose(fig.axes[2].lines[0].get_ydata(), 2e9 / rt.SPEED_OF_LIGHT)
    assert "ns" in fig.axes[3].get_xlabel()
    fig = rt.inspect_paths(channel)
    fig.canvas.draw()
    assert "direct" in fig.axes[0].get_title()
    profile = channel.to_cir().power_delay_profile()
    assert "RMS" in rt.plot_pdp(profile).axes[0].get_title()


def test_radar_and_beam_plots():
    f = 10e9 + np.arange(64) * 1e6
    tx = rt.Transmitter([0, 0, 0])
    target = rt.radar.PointTarget.from_rcs([2, 0, 0], 1, phase_rad=0)
    r = rt.radar.simulate(rt.Scene(), tx, rt.Receiver([0, 0, 0]), target, f)
    assert "range" in rt.plot_radar(r).axes[0].get_xlabel()
    cir = r.received.to_cir()
    pulse = rt.radar.pulse(cir, [1, 2, 1])
    matched = rt.plot_pulse(pulse).axes[1].lines[0]
    np.testing.assert_allclose(matched.get_xdata(), pulse.delay_s * 1e9)
    doppler = rt.radar.range_doppler([cir] * 8, np.arange(8) * 1e-3)
    assert "Delay" in rt.plot_range_doppler(doppler).axes[0].get_xlabel()
    beam = rt.beam.solve(rt.beam.Scene(), rt.beam.PlaneWave())
    fig = rt.plot_beam_section(beam, [-1, 0, 1], [0, 1, 2])
    np.testing.assert_allclose(fig.axes[0].collections[0].get_array(), 0, atol=1e-10)


def test_viewer_plane_and_monostatic():
    pytest.importorskip("pyvista")
    with np.errstate(divide="raise", invalid="raise"):
        plotter = rt.preview(rt.beam.Scene(), rt.beam.PlaneWave(), show=False)
        assert np.isfinite(plotter.bounds).all()
        plotter.close()
    scene = rt.Scene()
    scene.add(rt.Rectangle([2, 0, 0], [0, 1, 0], [0, 0, 1], 2, 1))
    result = rt.solve(scene, rt.Transmitter([0, 0, 0]), rt.Receiver([0, 0, 0]),
                      rt.SolverConfig(max_diffractions=1))
    for mode in ("level", "kind", "delay", "status"):
        p = rt.show_paths(result, show=False, color_by=mode, tap=0, show_edges=True)
        assert np.isfinite(p.bounds).all()
        p.close()


def test_blocker_and_screen_are_visible():
    scene = rt.Scene()
    scene.add(rt.Rectangle([1, 0, 0], [0, 1, 0], [0, 0, 1], 0.25, 0.4))
    h = rt.solve_channel(scene, rt.Transmitter([0, 0, 0]), rt.Receiver([2, 0, 0]),
                         [10e9, 10.01e9], max_reflections=0, max_diffractions=1)
    fig = rt.inspect_paths(h, max_rows=2)
    fig.canvas.draw()
    assert fig.axes[0].collections
    assert {t.get_text() for t in fig.axes[0].texts} == {"Tx", "Rx"}
    pytest.importorskip("pyvista")
    plotter = rt.show_paths(h.result, show=False, show_rejected=True)
    assert "blockers" in plotter.actors
    plotter.close()
