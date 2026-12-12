"""Validate footprint coordinates, classification and physical axis labels."""
import numpy as np
import pytest

import raytracing as rt
from raytracing import beam

mpl = pytest.importorskip("matplotlib")
mpl.use("Agg")
from matplotlib import pyplot as plt


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def simulate(source, scene=None):
    return beam.solve(scene or beam.Scene(), source, beam.SolverConfig(frequency_hz=10e9, max_distance=3))


def test_projected_astigmatic_ellipse_and_boundary_caution():
    c = np.sqrt(.75)
    direction = [.5, 0, c]
    source = beam.GaussianBeam(direction=direction, waist_radius=[.06, .12],
                               transverse_axis=[c, 0, -.5], polarization=[0, 1, 0])
    # Obliquity stretches the first radius. The other axis is perpendicular
    # to the plane of incidence. Use an offset centre to test translation.
    plane = rt.Rectangle([.025, 0, 0], [1, 0, 0], [0, 1, 0], .15, .5)
    fig = rt.plot_beam_footprint(simulate(source), plane)
    fig.canvas.draw()
    axis, budget = fig.axes
    contour = next(line for line in axis.lines if line.get_label() == "1/e field")
    np.testing.assert_allclose([min(contour.get_xdata()), max(contour.get_xdata())],
                               [-.025 - .06/c, -.025 + .06/c], atol=1e-12)
    np.testing.assert_allclose(np.ptp(contour.get_ydata()), .24, atol=1e-12)
    assert axis.get_xlabel() == "Local u (m)"
    assert axis.get_ylabel() == "Local v (m)"
    assert "reaches" in fig.get_suptitle()
    assert "Branch power (W)" == budget.get_xlabel()
    assert "Distance limit" in [t.get_text() for t in budget.get_yticklabels()]
    assert sum(p.get_width() for p in budget.patches) == pytest.approx(1)


def test_automatic_plane_detects_clipping_and_reports_termination():
    scene = beam.Scene()
    scene.add_surface(rt.Rectangle([0, 0, 1], [1, 0, 0], [0, 1, 0], .1, .1), rt.Material.pec())
    sim = simulate(beam.GaussianBeam(), scene)
    fig = rt.plot_beam_footprint(sim)
    assert "clipping" in fig.get_suptitle()
    assert "Object 0" in fig.axes[0].get_legend_handles_labels()[1]
    section = rt.plot_beam_section(sim, [-.2, 0, .2], [.1, .5, .9], threads=1)
    assert "clipping" in section.get_suptitle()
    assert np.isfinite(section.axes[0].collections[0].get_array()).all()
    with pytest.raises(IndexError):
        rt.plot_beam_footprint(sim, segment_index=100)


def test_box_face_and_explicit_disk_and_triangle():
    scene = beam.Scene()
    scene.add_volume(rt.Box([0, 0, 1], [1, 1, .1]), rt.Material.dielectric(4))
    sim = simulate(beam.GaussianBeam(), scene)
    for plane in (None, rt.Disk([0, 0, .5], [0, 0, 1], 1),
                  rt.Triangle([-2, -2, .5], [2, -2, .5], [0, 2, .5])):
        fig = rt.plot_beam_footprint(sim, plane)
        assert "fit inside" in fig.get_suptitle()
        assert np.isfinite(fig.axes[0].axis()).all()


def test_plane_wave_mixed_sources_and_absent_segments():
    plane = rt.Disk([0, 0, 1], [0, 0, 1], .2)
    wave = simulate(beam.PlaneWave())
    with np.errstate(divide="raise", invalid="raise"):
        fig = rt.plot_beam_footprint(wave, plane)
    assert "no finite footprint" in fig.get_suptitle()
    assert "W/m²" in fig.axes[1].get_xlabel()
    mixed = simulate([beam.PlaneWave(), beam.GaussianBeam()])
    assert "count" in rt.plot_beam_footprint(mixed, plane).axes[1].get_xlabel()
    scene = beam.Scene()
    scene.add_termination(rt.Box([0, 0, 0], [1, 1, 1]), volume=True)
    stopped = simulate(beam.GaussianBeam(), scene)
    fig = rt.plot_beam_section(stopped, [-.1, .1], [.1, .2])
    np.testing.assert_allclose(fig.axes[0].collections[0].get_array(), -100)
    assert "count" in fig.axes[1].get_xlabel()


def test_reject_invalid_observation_plane_or_slice():
    sim = simulate(beam.GaussianBeam())
    with pytest.raises(ValueError, match="free space"):
        rt.plot_beam_footprint(sim)
    with pytest.raises(ValueError, match="parallel"):
        rt.plot_beam_footprint(sim, rt.Disk([1, 0, 0], [1, 0, 0], .2))
    with pytest.raises(ValueError, match="outside"):
        rt.plot_beam_footprint(sim, rt.Disk([0, 0, 4], [0, 0, 1], .2))
    with pytest.raises(ValueError):
        rt.plot_beam_section(sim, [0, np.inf], [0, 1])
