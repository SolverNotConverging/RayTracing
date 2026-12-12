"""PyVista 3D views of scenes, point-ray paths and beam branches.

Each function returns the ``pyvista.Plotter``. With ``show=False`` it renders
off screen, which suits notebooks and ``screenshot`` export.
"""
import numpy as np

from . import _core
from ._core import beam as _beam

_SURFACE = "#a6b3cc"
_COLORS = {"dielectric": "#5a99c9", "opaque": "#d29b49", "termination": "#737b85",
           "launch": "#d64b35", "reflect": "#ad56a1", "transmit": "#298bc0"}


def _mesh(pv, shape, resolution=48):
    if isinstance(shape, _core.Box):
        meshes = [_mesh(pv, face, resolution) for face in _core.faces(shape)]
        return meshes[0].merge(meshes[1:])
    if isinstance(shape, _core.Sphere):
        return pv.Sphere(radius=shape.radius, center=shape.center, theta_resolution=resolution,
                         phi_resolution=resolution)
    if isinstance(shape, _core.Cylinder):
        return pv.Cylinder(center=shape.center, direction=shape.axis, radius=shape.radius,
                           height=2 * shape.half_length, resolution=resolution, capping=shape.capped)
    if isinstance(shape, _core.Disk):
        return pv.Disc(center=shape.center, normal=shape.normal, inner=0, outer=shape.radius, c_res=resolution)
    if isinstance(shape, _core.Rectangle):
        u, v, c = shape.half_width * shape.u, shape.half_height * shape.v, shape.center
        return pv.PolyData(np.array([c - u - v, c + u - v, c + u + v, c - u + v]), faces=[4, 0, 1, 2, 3])
    if isinstance(shape, _core.Triangle):
        return pv.PolyData(np.array([shape.a, shape.b, shape.c]), faces=[3, 0, 1, 2])
    raise TypeError(f"Unsupported shape {type(shape).__name__}")


def _polylines(pv, paths):
    paths = [np.asarray(p) for p in paths if len(p) >= 2]
    if not paths:
        return None
    lines, offset = [], 0
    for p in paths:
        lines.extend([len(p), *range(offset, offset + len(p))])
        offset += len(p)
    return pv.PolyData(np.concatenate(paths), lines=np.asarray(lines))


def _plotter(show, window_size, background="white"):
    import pyvista as pv

    plotter = pv.Plotter(off_screen=not show, window_size=window_size)
    plotter.set_background(background)
    plotter.add_axes()
    return pv, plotter


def _finish(plotter, show, screenshot):
    plotter.reset_camera()
    if show:
        plotter.show(screenshot=screenshot)
    elif screenshot is not None:
        plotter.screenshot(str(screenshot))
    return plotter


def show_paths(result, *, show=True, screenshot=None, window_size=(1000, 750), dynamic_range_db=60.0,
               color_by="level", tap=None, path_ids=None, show_edges=False, show_rejected=False):
    """Inspect a point solve by tap or path ID. Level is relative to the selected maximum."""
    if color_by not in ("level", "delay", "kind", "status") or not np.isfinite(dynamic_range_db) or dynamic_range_db <= 0:
        raise ValueError("Choose level, delay, kind or status and a positive dynamic range")
    if tap is not None and path_ids is not None:
        raise ValueError("Select either a tap or path IDs")
    ids = result.impulse_response.taps[tap].paths if tap is not None else path_ids
    paths = result.paths
    ids = list(range(len(paths)) if ids is None else ids)
    if any(i < 0 or i >= len(paths) for i in ids):
        raise IndexError("Invalid path ID")
    selected = [paths[i] for i in ids]
    pv, plotter = _plotter(show, window_size)
    blocked_by = set()
    if show_rejected:
        blocked_by = {c.refinement.geometry.blocking_surface for c in result.candidates}
        blocked_by.discard(None)
    for index, surface in enumerate(result.scene.surfaces):
        color = "#b94736" if index in blocked_by else _SURFACE
        plotter.add_mesh(_mesh(pv, surface), color=color, opacity=0.3, show_edges=show_edges)
    if blocked_by:
        labels = ", ".join(map(str, sorted(blocked_by)))
        plotter.add_text(f"Blocking surfaces (red)   {labels}", position="lower_right",
                         font_size=10, color="#922d20", name="blockers")
    if show_edges:
        edges = _polylines(pv, [[e.start, e.end] for e in _core.compile_geometry(result.scene).edges])
        if edges is not None:
            plotter.add_mesh(edges, color="#bf5a00", line_width=3)
    if show_rejected:
        rejected = _polylines(pv, [c.coarse_vertices for c in result.candidates
                                    if c.refinement.status != _core.RefinementStatus.CONVERGED])
        if rejected is not None:
            plotter.add_mesh(rejected, color="#aa3333", opacity=0.45)
    lines = _polylines(pv, [p.vertices for p in selected])
    if lines is None:
        plotter.add_text("No selected paths", font_size=11, color="black")
    else:
        lines.cell_data["Path ID"] = np.asarray(ids)
        args = {}
        if color_by == "level":
            levels = np.array([abs(p.coefficient) if p.field is not None else np.nan for p in selected])
            peak = np.nanmax(levels, initial=0)
            with np.errstate(divide="ignore"):
                data = np.maximum(20 * np.log10(levels / (peak or 1)), -dynamic_range_db)
            label = "dB rel. strongest selected path"
            args["clim"] = (-dynamic_range_db, 0)
        elif color_by == "delay":
            label = "Delay (ns)"
            data = [p.field.delay * 1e9 if p.field is not None else np.nan for p in selected]
        else:
            names = [p.kind if color_by == "kind" else
                     ("VALID" if p.field is not None else p.spreading.status.name) for p in selected]
            labels, data = np.unique(names, return_inverse=True)
            label = "Interaction" if color_by == "kind" else "Field status"
            args.update(annotations=dict(enumerate(labels.tolist())), categories=True,
                        scalar_bar_args={"n_labels": 0}, clim=(-0.5, len(labels) - 0.5))
        if np.isfinite(data).any():
            lines.cell_data[label] = data
            plotter.add_mesh(lines, scalars=label, cmap="viridis", nan_color="grey", line_width=4, **args)
        else:
            plotter.add_mesh(lines, color="grey", line_width=3)
            plotter.add_text("No finite path fields", font_size=11, color="black")
    extent = max(np.ptp(np.array(plotter.bounds).reshape(3, 2), axis=1).max(), 1e-3)
    tx, rx = result.transmitter.position, result.receiver.position
    if np.array_equal(tx, rx):
        plotter.add_mesh(pv.Sphere(radius=0.02 * extent, center=tx), color="#7631a1")
        plotter.add_point_labels([tx], ["Tx / Rx"], show_points=False, always_visible=True)
    else:
        for point, color in ((tx, "red"), (rx, "green")):
            plotter.add_mesh(pv.Sphere(radius=0.02 * extent, center=point), color=color)
    return _finish(plotter, show, screenshot)


def _add_beam_scene(pv, plotter, scene):
    for obj in scene.objects:
        mesh = _mesh(pv, obj.shape)
        if obj.material is None:
            plotter.add_mesh(mesh, style="wireframe", color=_COLORS["termination"])
        else:
            kind = "dielectric" if obj.material.kind == _core.MaterialKind.DIELECTRIC else "opaque"
            plotter.add_mesh(mesh, color=_COLORS[kind], opacity=0.25, show_edges=True)


def show_beams(simulation, *, show=True, screenshot=None, window_size=(1000, 750)):
    """Beam simulation: material objects and every branch segment, coloured by its last interaction."""
    pv, plotter = _plotter(show, window_size)
    _add_beam_scene(pv, plotter, simulation.scene)
    groups = {}
    for segment in simulation.segments:
        history = segment.state.history
        kind = "launch" if not history else history[-1].kind.name.lower()
        start = segment.state.position
        groups.setdefault(kind, []).append([start, start + segment.length * segment.state.direction])
    for kind, lines in groups.items():
        plotter.add_mesh(_polylines(pv, lines), color=_COLORS[kind], line_width=2)
    return _finish(plotter, show, screenshot)


def preview(scene, sources, *, frequency_hz=77e9, length=1.0, show=True, screenshot=None, window_size=(1000, 750)):
    """Beam scene and the unscattered 1/e envelopes of its sources, without tracing."""
    pv, plotter = _plotter(show, window_size)
    _add_beam_scene(pv, plotter, scene)
    ring = np.linspace(0, 2 * np.pi, 33)
    for source in sources if isinstance(sources, (list, tuple)) else [sources]:
        launched = source.launch(scene, frequency_hz)
        for state in launched if isinstance(launched, list) else [launched]:
            if not np.any(state.curvature.imag):
                plane = pv.Plane(center=state.position, direction=state.direction, i_size=length, j_size=length)
                plotter.add_mesh(plane, color=_COLORS["launch"], opacity=0.24)
                plotter.add_mesh(pv.Arrow(start=state.position, direction=state.direction, scale=length),
                                 color=_COLORS["launch"])
                plotter.add_text("Plane wave  /  launch plane", font_size=11, color="black")
                continue
            material = scene.material(state.region)
            k = 2 * np.pi * frequency_hz / _core.SPEED_OF_LIGHT * material.index(frequency_hz).real
            stations = []
            for z in np.linspace(0, length, 24):
                at = _beam.propagate(state, z, material, frequency_hz)
                values, vectors = np.linalg.eigh(at.curvature.imag)
                radii = np.sqrt(2 / (k * values))
                contour = vectors @ (radii[:, None] * np.array([np.cos(ring), np.sin(ring)]))
                stations.append(at.position[:, None] + at.basis @ contour)
            grid = np.asarray(stations).transpose(1, 2, 0)
            plotter.add_mesh(pv.StructuredGrid(*grid), color=_COLORS["launch"], opacity=0.25)
            plotter.add_mesh(pv.Line(state.position, state.position + length * state.direction),
                             color=_COLORS["launch"], line_width=3)
    return _finish(plotter, show, screenshot)
