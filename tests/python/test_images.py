"""End-to-end geometry, diagnostics and receiver snapshot regressions."""
import numpy as np
import pytest
import raytracing as rt


ORIGIN = [0, 0, 0]
Y, Z = [0, 1, 0], [0, 0, 1]


def link(scene, tx=ORIGIN, rx=ORIGIN, **settings):
    return rt.solve(scene, rt.Transmitter(tx), rt.Receiver(rx), rt.SolverConfig(**settings))


@pytest.mark.parametrize("count", [1, 2000])
def test_reciprocal_planar_paths(count):
    scene = rt.Scene()
    scene.add(rt.Rectangle([2, 0, 0], Y, Z, 3, 1))
    other = [1, 0.5, 0]
    a = link(scene, rx=other, ray_count=count)
    b = link(scene, tx=other, ray_count=count)
    for result in a, b:
        assert result.diagnostics.image_trials == 1
        assert result.diagnostics.launched_rays == 0
        assert result.diagnostics.field_count == result.diagnostics.tap_count == 2
        np.testing.assert_allclose(result.impulse_response.delays * rt.SPEED_OF_LIGHT,
                                   np.sqrt([1.25, 9.25]), atol=1e-12, rtol=0)
    np.testing.assert_allclose(a.impulse_response.coefficients, b.impulse_response.coefficients, atol=1e-10)
    for p, q in zip(sorted(a.paths, key=lambda x: x.kind), sorted(b.paths, key=lambda x: x.kind)):
        np.testing.assert_allclose(p.vertices, q.vertices[::-1], atol=1e-12)


@pytest.mark.parametrize("use_bvh", [False, True])
def test_rotated_mesh_diagonal_and_snapshot(use_bvh):
    # Hit a diagonal shared by two triangles with opposite normal signs.
    wall = rt.Scene()
    a, b, c, d = ([5, y, z] for y, z in ((-3, -3), (3, -3), (3, 3), (-3, 3)))
    rot = np.array([[0.6, -0.8, 0], [0.8, 0.6, 0], [0, 0, 1]])
    a, b, c, d = (rot @ p for p in (a, b, c, d))
    wall.add(rt.Triangle(a, b, c))
    wall.add(rt.Triangle(a, d, c), rt.Material.pec("same metal"))
    index = rt.compile_geometry(wall, use_bvh=use_bvh)
    assert list(index.patch_ids) == [0, 0]
    assert len(index.edges) == 4
    wall.add(rt.Sphere(rot @ [2, 0, 0], 0.1))
    assert len(index.scene) == 2
    res = rt.solve_compiled(index, rt.Transmitter(ORIGIN), rt.Receiver(ORIGIN),
                            rt.SolverConfig(max_reflections=1, ray_count=1))
    assert len(res.paths) == 1
    assert res.paths[0].refinement.geometry.reflections[0].patch_index == 0
    assert res.paths[0].field.path_length == pytest.approx(10)
    assert abs(res.paths[0].coefficient) == pytest.approx(0.1)
    assert not index.visible(ORIGIN, rot @ [6, 0, 0])


def test_higher_order_budget_and_blocked_direct_path():
    scene = rt.Scene()
    for x in (1, -1):
        scene.add(rt.Rectangle([x, 0, 0], Y, Z, 3, 3))
    res = link(scene, max_reflections=2, ray_count=1, image_budget=0)
    assert res.diagnostics.image_budget_exhausted
    assert res.diagnostics.image_trials == 2
    assert res.diagnostics.launched_rays == sum(res.trace_status_counts) == 1
    assert res.diagnostics.candidate_count == sum(res.diagnostics.refinement_status_counts)
    blocked = link(scene, rx=[2, 0, 0], max_reflections=0)
    assert blocked.diagnostics.tap_count == 0
    report = blocked.candidates[0].refinement.geometry
    assert report.status == rt.SequenceStatus.FINAL_SEGMENT_BLOCKED
    assert report.blocking_surface == 0


def test_failed_receiver_projection_is_atomic():
    scene = rt.Scene()
    scene.add(rt.Rectangle([1, 0, 0], Y, Z, 3, 3))
    result = link(scene, rx=[0, 0.5, 0])
    before = result.impulse_response.coefficients.copy()
    original_fields = [p.coefficient for p in result.paths]
    invalid = rt.Antenna(rt.Isotropic())
    for calibration in (complex(np.nan), complex(1.7e308)):
        invalid.receive_calibration = calibration
        with pytest.raises(ValueError):
            rt.set_receiver_antenna(result, invalid)
        assert result.receiver.antenna.receive_calibration == 1
        assert [p.coefficient for p in result.paths] == original_fields
        np.testing.assert_array_equal(result.impulse_response.coefficients, before)
    updated = result.with_receiver(rt.ShortDipole())
    assert isinstance(updated.receiver.antenna.model, rt.ShortDipole)
    assert isinstance(result.receiver.antenna.model, rt.Isotropic)
    np.testing.assert_array_equal(result.impulse_response.coefficients, before)
    assert not np.allclose(updated.impulse_response.coefficients, before)
    result.config.frequency_hz = 5e9
    assert result.config.frequency_hz == result.impulse_response.frequency_hz


@pytest.mark.parametrize("reverse", [False, True])
def test_conflicting_coplanar_materials_are_rejected(reverse):
    scene = rt.Scene()
    materials = [rt.Material.dielectric(4), rt.Material.pec()]
    for material in materials[::-1] if reverse else materials:
        scene.add(rt.Rectangle([1, 0, 0], Y, Z, 3, 3), material)
    with pytest.raises(ValueError, match="Overlapping coplanar"):
        link(scene)
