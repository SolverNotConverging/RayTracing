"""Scientific plots for measured and simulated propagation. Imports remain headless-safe."""
import numpy as np

from . import _core
from ._core import SPEED_OF_LIGHT

__all__ = ["plot_channel", "plot_pdp", "plot_pulse", "plot_range_doppler",
           "plot_beam_section", "plot_beam_footprint", "inspect_paths", "plot_radar"]


def _level(value, floor=-100, reference=1.0):
    if not np.isfinite(floor) or floor >= 0:
        raise ValueError("Expected a negative finite floor in dB")
    with np.errstate(divide="ignore"):
        return np.maximum(floor, 20 * np.log10(np.abs(value) / reference))


def _style(*axes):
    for ax in axes:
        ax.grid(axis="y", color="#dbe1e6", linewidth=0.7)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)


def plot_channel(channel, *, window="hann", time_origin_s=0.0, nfft=None, floor_db=-140):
    """Amplitude, unwrapped phase, group delay and band-limited magnitude.

    Dashed lines indicate geometric delays. A known path can be much weaker than
    a sidelobe. Its marker does not imply that the receiver resolves that path.
    """
    import matplotlib.pyplot as plt

    cir = channel.to_cir(window=window, time_origin_s=time_origin_s, nfft=nfft)
    fig, axes = plt.subplots(2, 2, layout="constrained", figsize=(10, 6))
    (mag, phase), (group, delay) = axes
    f = channel.frequencies_hz * 1e-9
    ref = "dB" if channel.units == "1" else f"dB re 1 {channel.units}"
    mag.plot(f, _level(channel.values, floor_db), color="#20587a")
    mag.set(xlabel="Frequency (GHz)", ylabel=f"Magnitude ({ref})", title="Transfer function")
    gd = channel.group_delay_s()
    angles = np.full(len(f), np.nan)
    for segment in np.ma.clump_unmasked(np.ma.masked_invalid(gd)):
        angles[segment] = np.unwrap(np.angle(channel.values[segment]))
    phase.plot(f, angles, color="#a43e27")
    phase.set(xlabel="Frequency (GHz)", ylabel="Phase (rad)", title="Unwrapped phase")
    group.plot(f, gd * 1e9, color="#106e68")
    group.set(xlabel="Frequency (GHz)", ylabel="Group delay (ns)", title="Phase slope")
    delay.plot(cir.delay_s * 1e9, _level(cir.samples, floor_db), color="#20587a")
    if channel.delays is not None:
        for t in np.unique(channel.delays):
            if cir.delay_s[0] <= t <= cir.delay_s[-1]:
                delay.axvline(t * 1e9, linestyle="--", color="#a43e27", alpha=0.45, linewidth=0.8)
    delay.set(xlabel="Delay (ns)", ylabel=f"Magnitude ({ref})",
              title=f"Sampled response · {window if isinstance(window, str) else 'custom'} window")
    _style(*axes.flat)
    return fig


def plot_pdp(profile, ax=None, *, excess=False, floor_db=-80):
    """Power per delay sample, relative to the peak after any caller-specified gating."""
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(layout="constrained")
    peak = profile.power.max(initial=0)
    if peak:
        delay = profile.excess_delay_s if excess else profile.delay_s
        ax.plot(delay * 1e9, _level(np.sqrt(profile.power / peak), floor_db), color="#20587a")
        title = f"{profile.realizations} record(s) · RMS spread {profile.rms_delay_spread_s * 1e9:.3g} ns"
    else:
        title = "No arrivals above threshold"
    ax.set(xlabel="Excess delay (ns)" if excess else "Delay (ns)", ylabel="Power (dB re peak)", title=title)
    _style(ax)
    return ax.figure


def plot_radar(response, *, window="hann", nfft=None, floor_db=-160):
    """Show target, background, leakage and combined matched-port response."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(layout="constrained", figsize=(8.5, 4))
    for source, label, color in ((response.background, "Background", "#62798c"),
                                 (response.leakage, "Leakage", "#ca9c25"),
                                 (response.target, "Target", "#c04629"),
                                 (response.received, "Received", "#1a665f")):
        cir = source.to_cir(window=window, nfft=nfft)
        x = cir.delay_s * (SPEED_OF_LIGHT / 2 if response.monostatic else 1e9)
        ax.plot(x, _level(cir.samples, floor_db), label=label, color=color,
                linestyle="--" if label == "Received" else "-")
    ax.set(xlabel="Equivalent range (m)" if response.monostatic else "Bistatic delay (ns)",
           ylabel="Matched-port magnitude (dB)", title="Radar response")
    ax.legend(frameon=False, ncols=2)
    _style(ax)
    return fig


def plot_pulse(pulse):
    """Display raw and matched-filter data on their own time references."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1, layout="constrained", sharex=True)
    axes[0].plot(pulse.raw_time_s * 1e9, np.abs(pulse.raw), color="#20587a")
    axes[0].set(ylabel="Raw magnitude")
    axes[1].plot(pulse.delay_s * 1e9, np.abs(pulse.matched), color="#c04629")
    axes[1].set(xlabel="Time or lag (ns)", ylabel="Matched magnitude")
    _style(*axes)
    return fig


def plot_range_doppler(data, *, monostatic=False, floor_db=-60):
    """Use an equivalent range axis only for a monostatic propagation delay."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(layout="constrained", figsize=(8, 4))
    x = data.delay_s * (SPEED_OF_LIGHT / 2 if monostatic else 1e9)
    level = _level(data.values, floor_db, np.max(abs(data.values)) or 1.0)
    mesh = ax.pcolormesh(x, data.doppler_hz, level, cmap="magma", shading="nearest", vmin=floor_db, vmax=0)
    fig.colorbar(mesh, ax=ax, label="Level (dB re peak)")
    ax.set(xlabel="Equivalent range (m)" if monostatic else "Delay (ns)",
           ylabel="Doppler (Hz, positive approaching)", title="Coherent slow-time spectrum")
    return fig


def _beam_budget(simulation, ax, segments):
    """Keep launch power separate from the fates of the traced branches."""
    balance = simulation.power_balance()
    launched = balance.pop("launched")
    # Plane-wave launch weights are flux densities. For mixed sources a
    # single power axis would combine incompatible units.
    launches = [s.state for s in segments if not s.state.history]
    plane = {not np.any(state.curvature.imag) for state in launches}
    if len(plane) == 1:
        unit = "W/m²" if True in plane else "W"
        label = f"Power per launch area ({unit})" if True in plane else f"Branch power ({unit})"
        heading = f"{launched:.4g} {unit} launched"
        values = {k: v for k, v in balance.items() if v != 0}
    else:
        from collections import Counter
        values = Counter(t.reason.name.lower() for t in simulation.terminals)
        heading = "Mixed launch units" if plane else "No propagated segments"
        label = "Terminated branches (count)"

    values = sorted(values.items(), key=lambda item: -abs(item[1]))
    labels = [name.replace("_", " ").capitalize() for name, _ in values]
    colours = {"absorbed": "#c96a30", "interface_flux_residual": "#8a5077", "terminated": "#12796e"}
    ax.barh(labels, [value for _, value in values], height=0.55,
            color=[colours.get(name, "#20587a") for name, _ in values])
    if values:
        for row, (_, value) in enumerate(values):
            ax.annotate(f"{value:.3g}", (max(value, 0), row), xytext=(4, 0), textcoords="offset points",
                        va="center", fontsize=9)
        ax.margins(x=0.32, y=0.15)
        extra = max(0, (4 - len(values)) / 2)
        ax.set_ylim(-.6 - extra, len(values) - .4 + extra)
    else:
        ax.text(.5, .5, "No nonzero branches", ha="center", transform=ax.transAxes)
    ax.invert_yaxis()
    ax.set(xlabel=label, title=f"Branch outcomes  ·  {heading}")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="#dbe1e6", linewidth=.7)
    ax.set_axisbelow(True)


def _beam_plane(simulation, segment):
    """Recover the specific planar face at the end of an incident segment."""
    scene = simulation.scene
    state = segment.state
    hit = scene.next_event(state.position, state.direction, segment.length + scene.tolerance)
    if hit is None:
        raise ValueError("This segment ends in free space. Supply a receive plane.")
    shape = scene.objects[hit.object].shape
    if isinstance(shape, _core.Box):
        shape = min(_core.faces(shape), key=lambda face: np.linalg.norm(np.cross(face.u, face.v) - hit.normal))
    elif isinstance(shape, _core.Cylinder) and shape.capped and abs(shape.axis @ hit.normal) > 1 - 1e-10:
        shape = _core.Disk(shape.center + shape.half_length * hit.normal, hit.normal, shape.radius)
    return shape, f"Object {hit.object}"


def _plane_coordinates(plane):
    """Return the origin, two in-plane axes and a counterclockwise boundary in metres."""
    if isinstance(plane, _core.Rectangle):
        axes = np.column_stack((plane.u, plane.v))
        extent = np.array([plane.half_width, plane.half_height])
        if not np.all(np.isfinite(extent) & (extent > 0)) or not np.allclose(axes.T @ axes, np.eye(2), atol=1e-10):
            raise ValueError("Expected a nondegenerate rectangle with orthonormal axes")
        return plane.center, axes, extent * [[-1, -1], [1, -1], [1, 1], [-1, 1]]
    if isinstance(plane, _core.Disk):
        if not (np.isfinite(plane.radius) and plane.radius > 0 and np.isclose(np.linalg.norm(plane.normal), 1)):
            raise ValueError("Expected a positive disk radius and a unit normal")
        angles = np.linspace(0, 2 * np.pi, 257, endpoint=False)
        boundary = plane.radius * np.column_stack((np.cos(angles), np.sin(angles)))
        return plane.center, _core.beam.frame(plane.normal), boundary
    if isinstance(plane, _core.Triangle):
        points = np.array([plane.a, plane.b, plane.c])
        centre = points.mean(axis=0)
        u = plane.b - plane.a
        n = np.cross(u, plane.c - plane.a)
        if np.linalg.norm(n) == 0:
            raise ValueError("Expected a nondegenerate triangle")
        u /= np.linalg.norm(u)
        axes = np.column_stack((u, np.cross(n / np.linalg.norm(n), u)))
        return centre, axes, (points - centre) @ axes
    raise ValueError("Select a planar hit or pass a Rectangle, Triangle or Disk")


def plot_beam_footprint(simulation, plane=None, *, segment_index=0):
    """Plot the local Gaussian footprint on a finite surface and the branch budget.

    With no plane argument the selected segment must end on a planar face.
    Alternatively pass a Rectangle, Triangle or Disk intersecting the segment's
    axis. The axes follow the rectangle's local frame, the first triangle edge,
    or the disk's transverse frame. Distances are in metres.

    Ellipses project the transverse 1/e field radii along the central ray at
    the plane crossing. This local approximation ignores beam evolution within
    the tilted footprint. A boundary crossing is a geometric caution. The
    solver transports the whole beam and does not clip it to this outline.
    Branch powers exclude coherent interference.
    """
    import matplotlib.pyplot as plt

    segments = simulation.segments
    if not 0 <= segment_index < len(segments):
        raise IndexError("Select an existing propagated beam segment")
    segment = segments[segment_index]
    state = segment.state
    automatic = plane is None
    plane, name = _beam_plane(simulation, segment) if automatic else (plane, "Receive aperture")
    origin, axes, boundary = _plane_coordinates(plane)
    if not all(np.isfinite(v).all() for v in (origin, axes, boundary)):
        raise ValueError("Plane geometry must be finite")
    normal = np.cross(axes[:, 0], axes[:, 1])
    cosine = state.direction @ normal
    if abs(cosine) <= 1e-10:
        raise ValueError("The beam axis is parallel to the selected plane")
    distance = (origin - state.position) @ normal / cosine
    tol = simulation.scene.tolerance
    if not -tol <= distance <= segment.length + tol:
        raise ValueError("The selected plane is outside the beam segment")
    distance = np.clip(distance, 0, segment.length)
    at = _core.beam.propagate(state, distance, segment.material, segment.frequency_hz)
    centre = (at.position - origin) @ axes
    widths = segment.radii(distance)

    fig, (ax, budget) = plt.subplots(1, 2, layout="constrained", figsize=(10.5, 5),
                                     width_ratios=[1.35, 1])
    ax.fill(*boundary.T, facecolor="#f1f5f8", edgecolor="#27455b", linewidth=1.6, label=name)
    if np.isfinite(widths).all():
        # Rotate the principal axes of the complex curvature before projecting.
        _, vectors = np.linalg.eigh(at.curvature.imag)
        projection = np.eye(3) - np.outer(state.direction, normal) / cosine
        ellipse = axes.T @ projection @ at.basis @ vectors @ np.diag(widths)
        theta = np.linspace(0, 2 * np.pi, 361)
        ring = (ellipse @ np.array([np.cos(theta), np.sin(theta)])).T
        # The support function gives the exact projected extent in each
        # polygon edge normal. The disk uses an inscribed polygon.
        edges = np.roll(boundary, -1, axis=0) - boundary
        inward = np.column_stack((-edges[:, 1], edges[:, 0]))
        margins = np.sum(inward * (centre - boundary), axis=1)
        extent = np.linalg.norm(inward @ ellipse, axis=1)
        for scale, label, style in ((1, "1/e field", "-"), (3, "3 radii", "--")):
            colour = "#b64223" if np.any(margins <= scale * extent) else "#10766c"
            ax.plot(*(centre + scale * ring).T, ls=style, lw=1.8, color=colour, label=label)
        caution = np.any(margins <= 3 * extent)
        status = "Footprint reaches the boundary" if caution else "Three radii fit inside the boundary"
    else:
        caution = True
        status = "Plane wave has no finite footprint"
    if caution:
        status += " · " + ("clipping is not modelled" if automatic else "finite receive area")
    ax.plot(*centre, marker="+", markersize=10, color="#172838", label="Beam axis")
    ax.set(xlabel="Local u (m)", ylabel="Local v (m)", aspect="equal",
           title=f"Branch {state.branch}  ·  {segment.frequency_hz/1e9:g} GHz")
    ax.margins(.1)
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.16), ncols=2, frameon=False, fontsize=9)
    _beam_budget(simulation, budget, segments)
    fig.suptitle(status, color="#9c381e" if caution else "#10766c", fontsize=13)
    return fig


def plot_beam_section(simulation, x_m, z_m, *, y_m=0.0, floor_db=-100, threads=0):
    """XZ field slice and branch termination budget, with edge-clipping cautions.

    Field is coherent. Power bars sum individual branches without interference
    and exclude the source total. Plane waves use power per unit launch area.
    Mixed launch types are displayed as counts.
    """
    import matplotlib.pyplot as plt

    x, z = np.asarray(x_m, float), np.asarray(z_m, float)
    if any(a.ndim != 1 or len(a) < 2 or not np.isfinite(a).all()
           or not np.all(np.diff(a) > 0) for a in (x, z)) or not np.isfinite(y_m):
        raise ValueError("Specify increasing x and z axes and a finite y")
    xx, zz = np.meshgrid(x, z)
    pts = np.column_stack((xx.ravel(), np.full(xx.size, y_m), zz.ravel()))
    e = np.linalg.norm(simulation.fields_at(pts, threads=threads), axis=1).reshape(xx.shape)
    fig, (field, budget) = plt.subplots(1, 2, layout="constrained", figsize=(11, 4), width_ratios=[1.8, 1])
    image = field.pcolormesh(x, z, _level(e, floor_db), shading="nearest", cmap="viridis")
    fig.colorbar(image, ax=field, label="|E| (dB re 1 V/m)")
    field.set(xlabel="x (m)", ylabel="z (m)", title=f"Field at y = {y_m:g} m")
    _beam_budget(simulation, budget, simulation.segments)
    clipping = sum("clipping" in warning for warning in simulation.warnings)
    if clipping:
        noun = "branch" if clipping == 1 else "branches"
        fig.suptitle(f"Footprint near an edge on {clipping} {noun} · clipping is not modelled",
                     color="#9c381e", fontsize=12)
    elif simulation.warnings:
        fig.suptitle(simulation.warnings[0], fontsize=10)
    return fig


def inspect_paths(channel, *, tone=None, order_by="delay_s", max_rows=12):
    """Select a table row or a delay marker to highlight a path in 3D.

    Displays ungrouped arrivals. Select a column heading to sort by ID, kind,
    delay or magnitude. Only the first max_rows are listed at once.
    """
    import matplotlib.pyplot as plt

    rows = channel.path_table(tone)
    if not rows or not channel.vertices or channel.contributions is None or channel.delays is None:
        raise ValueError("A spectrum with geometry, delays and path coefficients is required")
    if max_rows < 1:
        raise ValueError("max_rows must be positive")
    for row, points in zip(rows, channel.vertices):
        row["vertices"] = points
        row["magnitude"] = abs(row["coefficient"])
    fig = plt.figure(layout="constrained", figsize=(11, 6))
    grid = fig.add_gridspec(2, 2, width_ratios=[1.35, 1])
    space = fig.add_subplot(grid[:, 0], projection="3d")
    delay = fig.add_subplot(grid[0, 1])
    table = fig.add_subplot(grid[1, 1])
    table.axis("off")
    # Include the physical screen or reflector in a live solve. Archived
    # channels may carry only the vertices of the verified paths.
    if channel.result is not None and hasattr(channel.result, "scene"):
        from ._core import Rectangle, Triangle
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection

        faces = []
        for surface in channel.result.scene.surfaces:
            if isinstance(surface, Rectangle):
                u, v = surface.half_width * surface.u, surface.half_height * surface.v
                c = surface.center
                faces.append([c-u-v, c+u-v, c+u+v, c-u+v])
            elif isinstance(surface, Triangle):
                faces.append([surface.a, surface.b, surface.c])
        if faces:
            space.add_collection3d(Poly3DCollection(faces, facecolors="#80a4c2", edgecolors="#427296",
                                                    linewidths=0.7, alpha=0.16))
    for row in rows:
        space.plot(*row["vertices"].T, color="#94a9ba", linewidth=1)
    tx, rx = rows[0]["vertices"][[0, -1]]
    if np.array_equal(tx, rx):
        space.text(*tx, "Tx / Rx", color="#142e44")
    else:
        space.text(*tx, "Tx", color="#142e44")
        space.text(*rx, "Rx", color="#142e44")
    xyz = np.concatenate(channel.vertices)
    space.set_box_aspect(np.maximum(np.ptp(xyz, axis=0), 0.15 * np.ptp(xyz, axis=0).max()))
    space.set(xlabel="x (m)", ylabel="y (m)", zlabel="z (m)")
    focus, = space.plot([], [], [], "o-", color="#b64223", linewidth=2)
    markers = delay.scatter([r["delay_s"] * 1e9 for r in rows], [r["magnitude"] for r in rows],
                            color="#20587a", picker=6)
    selected, = delay.plot([], [], "o", color="#b64223")
    delay.set(xlabel="Delay (ns)", ylabel="Port magnitude" if channel.units == "1" else f"Magnitude ({channel.units})")
    _style(delay)
    columns = ("path_id", "kind", "delay_s", "magnitude")
    labels = ("Path", "Type", "ns", "Magnitude")
    table_view = table.table(cellText=[[""] * 4 for _ in rows[:max_rows]], colLabels=labels,
                             colWidths=[0.13, 0.38, 0.22, 0.27], bbox=[0, 0, 1, 1])
    table_view.auto_set_font_size(False)
    table_view.set_fontsize(8)
    order = list(range(len(rows)))
    state = {"selected": 0, "sort": None, "descending": False, "page": 0}

    def highlight(i):
        row = rows[i]
        state["selected"] = i
        focus.set_data_3d(*row["vertices"].T)
        selected.set_data([row["delay_s"] * 1e9], [row["magnitude"]])
        space.set_title(f"Path {row['path_id']} · {row['kind']} · {row['length_m']:.4g} m")
        start = min(order.index(i) // max_rows * max_rows, max(len(rows) - max_rows, 0))
        state["page"] = start
        for j, index in enumerate(order[start:start + max_rows], 1):
            r = rows[index]
            fields = (r["path_id"], r["kind"], f"{r['delay_s'] * 1e9:.4g}", f"{r['magnitude']:.4g}")
            for k, value in enumerate(fields):
                cell = table_view[j, k]
                cell.get_text().set_text(str(value))
                cell.set_facecolor("#f9ddcb" if index == i else "white")
        fig.canvas.draw_idle()

    def sort(key):
        if key not in columns:
            raise ValueError(f"Sort key must be in {columns}")
        state["descending"] = state["sort"] == key and not state["descending"]
        state["sort"] = key
        order.sort(key=lambda i: rows[i][key], reverse=state["descending"])
        highlight(order[0])

    def pick(event):
        if event.artist is markers and len(event.ind):
            highlight(event.ind[0])

    def click(event):
        if event.inaxes is table:
            for (j, k), cell in table_view.get_celld().items():
                if cell.contains(event)[0]:
                    if j == 0:
                        sort(columns[k])
                    else:
                        highlight(order[state["page"] + j - 1])
                    return

    def keypress(event):
        if event.key in ("up", "down"):
            index = order.index(state["selected"]) + (1 if event.key == "down" else -1)
            highlight(order[index % len(order)])

    fig.canvas.mpl_connect("pick_event", pick)
    fig.canvas.mpl_connect("button_press_event", click)
    fig.canvas.mpl_connect("key_press_event", keypress)
    sort(order_by)
    return fig
