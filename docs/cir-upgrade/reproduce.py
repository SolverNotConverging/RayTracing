"""Probes for the CIR review. Run against a build of the intended revision.

Print observations, including known failures. Exit status is not a regression gate.
Only --coverage writes a figure. The --viz probe uses off-screen rendering.
"""

import argparse
import math
from statistics import median
from timeit import repeat

import numpy as np
import raytracing as rt
from raytracing import beam


ORIGIN = [0, 0, 0]
Y, Z = [0, 1, 0], [0, 0, 1]
F = 77e9


def wall(x, height=3):
    return rt.Rectangle([x, 0, 0], Y, Z, 3, height)


def point(scene, tx=ORIGIN, rx=ORIGIN, **options):
    return rt.solve(scene, rt.Transmitter(tx), rt.Receiver(rx), rt.SolverConfig(**options))


def describe(label, result):
    response = result.impulse_response
    levels = abs(response.frequency_response())
    print(label, "delays (ns)", response.delays * 1e9, "|H(0)|", f"{levels:.9g}",
          "spreading", [p.spreading.status.name for p in result.paths])


def paths():
    scene = rt.Scene()
    scene.add(wall(2, 1))
    other = [1, 0.5, 0]
    for count in (2000, 4000):
        describe(f"{count} forward", point(scene, rx=other, ray_count=count))
        describe(f"{count} reverse", point(scene, tx=other, ray_count=count))

    for x in (1, 5):
        scene = rt.Scene()
        scene.add(wall(x))
        for count in (2000, 20000):
            describe(f"{count} wall at {x} m", point(scene, ray_count=count, max_reflections=1))

    scene = rt.Scene()
    a, b, c, d = [1, -3, -3], [1, 3, -3], [1, 3, 3], [1, -3, 3]
    scene.add(rt.Triangle(a, b, c))
    scene.add(rt.Triangle(a, c, d))
    describe("wall at 1 m split along AC", point(scene, max_reflections=1))

    materials = [rt.Material.pec(), rt.Material.dielectric(4)]
    for order in (materials, materials[::-1]):
        scene = rt.Scene()
        for material in order:
            scene.add(wall(1), material)
        try:
            describe(f"overlap, {order[0].name} first", point(scene, max_reflections=1))
        except ValueError as exc:
            print("overlap rejected", exc)


def interfaces():
    # Independent TE plane-wave transfer through a parallel slab in air.
    # The conserved transverse wavenumber divided by k0 is sin(30 degrees).
    f = 10e9
    q0 = math.sqrt(0.75)
    src = beam.PlaneWave(direction=[0.5, 0, q0], polarization=Y)
    cfg = beam.SolverConfig(frequency_hz=f, max_distance=3, max_interactions=16, min_power_fraction=0)
    for eps in (4, 4 + 1e-10j, 4 + 0.02j):
        scene = beam.Scene()
        scene.add_volume(rt.Box([0, 0, 0.5], [2, 2, 0.01]), rt.Material.dielectric(eps))
        sim = beam.solve(scene, src, cfg)
        q = np.sqrt(eps - 0.25)
        r = (q - q0) / (q + q0)
        p = np.exp(2j * np.pi * f * q * 0.02 / rt.SPEED_OF_LIGHT)
        reference = (1 - r**2) * p / (1 - (r * p)**2)
        print("TE slab", eps, "|Ey|", abs(sim.field_at([0.57, 0, 1])[1]),
              "infinite slab |T|", abs(reference))

    air = rt.Material.vacuum()
    coeffs = rt.fresnel(air, rt.Material.dielectric(1, mu=4), 1, f)
    print("magnetic interface, normal incidence", coeffs.ts, coeffs.tp, "expected", 4 / 3)
    for medium in (air, rt.Material.dielectric(1), rt.Material.dielectric(1, name="vacuum")):
        scene = beam.Scene()
        scene.add_volume(rt.Box([0, 0, 0.5], [2, 2, 0.05]), medium)
        sim = beam.solve(scene, beam.PlaneWave(), beam.SolverConfig(frequency_hz=f, max_interactions=0))
        print("vacuum volume", medium.name, "|Ex|", abs(sim.field_at(Z)[0]))


def aperture():
    # Unit x-polarized aperture. Integrate its far-field power over the front
    # hemisphere and divide by area / (2 eta0). NumPy sinc includes pi.
    size = 75
    width = size * rt.SPEED_OF_LIGHT / F
    antenna = rt.Antenna(rt.RectangularAperture(width, width))
    power = antenna.reference_power(F) * 2 * rt.FREE_SPACE_IMPEDANCE / width**2
    print("75 wavelength square, normalized power", power)
    for n in (128, 512, 1024):
        u, weights = np.polynomial.legendre.leggauss(n)
        z = (u[:, None] + 1) / 2
        phi = np.pi * (np.arange(2 * n) + 0.5) / n
        rho = np.sqrt(1 - z**2)
        x, y = rho * np.cos(phi), rho * np.sin(phi)
        intensity = (size * np.sinc(size * x) * np.sinc(size * y))**2 * (x**2 + z**2)
        reference = np.pi * (weights @ intensity.mean(axis=1))
        print(f"{n} x {2*n} hemisphere", reference, "Rx bias (dB)", 10 * np.log10(reference / power))


def responses():
    def dipole(f):
        return rt.solve(rt.Scene(), rt.Transmitter(ORIGIN, rt.ShortDipole()), rt.Receiver([1, 0, 0]),
                        rt.SolverConfig(frequency_hz=f, max_reflections=0)).impulse_response

    frozen = dipole(10e9).frequency_response(1e9)
    reevaluated = dipole(11e9).frequency_response()
    print("10 GHz + 1 GHz offset, |fresh| / |offset|", abs(reevaluated / frozen))

    result = point(rt.Scene(), rx=[1, 0, 0])
    try:
        rt.set_receiver_antenna(result, rt.ShortDipole(-1))
    except ValueError:
        print("Rx model after rejected update", type(result.receiver.antenna.model).__name__)

    scene = beam.Scene()
    scene.add_volume(rt.Box([0, 0, 0.5], [2, 2, 0.05]), rt.Material.dielectric(4))
    cfg = beam.SolverConfig(frequency_hz=10e9, max_distance=4, max_interactions=10, min_power_fraction=0)
    sim = beam.solve(scene, beam.PlaneWave(), cfg)
    for tol in (0, np.nan, np.inf):
        try:
            print("beam grouping", tol, "taps", len(sim.impulse_response(Z, delay_tolerance=tol).taps))
        except ValueError:
            print("beam grouping", tol, "rejected")
    try:
        sim.config.frequency_hz = 12e9
        print("after config edit, response / original (Hz)", sim.impulse_response(Z).frequency_hz, cfg.frequency_hz)
    except AttributeError:
        print("config edit rejected")


def timing():
    def milliseconds(fn, calls):
        fn()
        return median(repeat(fn, number=calls, repeat=7)) * 1000 / calls

    for n in (0, 16, 128, 1024):
        scene = rt.Scene()
        for i in range(n):
            scene.add(rt.Sphere([3 + (i % 32) * 0.2, (i // 32) * 0.2, 1], 0.05))
        tx, rx = rt.Transmitter(ORIGIN), rt.Receiver([1, 0, 0])
        cfg = rt.SolverConfig(ray_count=2000, max_reflections=1)
        elapsed = milliseconds(lambda: rt.solve(scene, tx, rx, cfg), 3)
        print(n, "spheres, ms/solve", f"{elapsed:.4f}")
    for model, calls in ((rt.Isotropic(), 1000), (rt.ThinWireDipole(), 5), (rt.RectangularAperture(), 5)):
        antenna = rt.Antenna(model)
        elapsed = milliseconds(lambda: antenna.receive(Z, [1, 0, 0], F), calls)
        print(type(model).__name__, "ms/receive", f"{elapsed:.6f}")


def coverage(output):
    """Rotate one PEC wall about colocated ports. Every scene has a specular return."""
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    ranges = np.arange(1, 10, 0.5)
    angles = np.deg2rad(np.arange(360))
    counts = (2000, 8000, 20000)
    hits = np.zeros((len(counts), len(ranges)), dtype=int)
    for i, distance in enumerate(ranges):
        for angle in angles:
            u, v = np.cos(angle), np.sin(angle)
            scene = rt.Scene()
            scene.add(rt.Rectangle([distance * u, distance * v, 0], [-v, u, 0], Z, 3, 3))
            for j, count in enumerate(counts):
                response = point(scene, ray_count=count, max_reflections=1).impulse_response
                expected = 2 * distance / rt.SPEED_OF_LIGHT
                if len(response.taps) == 1 and abs(response.delays[0] - expected) < 1e-13:
                    hits[j, i] += 1
    print("distances (m)", ranges)
    fig = Figure(figsize=(9, 4.6), layout="constrained")
    ax = fig.subplots()
    colors = ("#b64223", "#00796f", "#25498a")
    for count, found, color, marker in zip(counts, hits, colors, ("o", "s", "^")):
        print(count, "launches, correct single arrivals out of", len(angles), found)
        ax.plot(ranges, found / len(angles), marker=marker, ms=5, lw=2.1, color=color,
                label=f"{count:,} launches")
    ax.set_title("How often does the solver recover the wall echo?", loc="left",
                 fontsize=15, fontweight="bold", color="#182c45", pad=14)
    ax.set(xlabel="One-way distance to wall (m)", ylabel="Orientations with the expected echo",
           xticks=np.arange(1, 10), yticks=np.arange(0, 1.01, 0.2), ylim=(-0.04, 1.08))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dee5eb")
    ax.legend(frameon=False, loc="upper right", fontsize=10)
    fig.supxlabel("Monostatic  ·  360 wall orientations per distance  ·  77 GHz  ·  0.12 m capture radius",
                  fontsize=10, color="#456078")
    fig.savefig(output, dpi=165)


def plots():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pyvista as pv

    scene = rt.Scene()
    scene.add(wall(1))
    blocked = point(scene, rx=[2, 0, 0], max_reflections=0)
    try:
        rt.plot_impulse_response(blocked.impulse_response)
        print("empty plot succeeded")
    except ValueError as exc:
        print("empty plot", exc)
    finally:
        plt.close("all")
    try:
        with np.errstate(divide="raise", invalid="raise"):
            rt.preview(beam.Scene(), beam.PlaneWave(), show=False)
        print("plane wave preview succeeded")
    except FloatingPointError as exc:
        print("plane wave preview", exc)
    finally:
        pv.close_all()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timing", action="store_true", help="also time CPU calls")
    parser.add_argument("--viz", action="store_true", help="also exercise the optional plotting extra")
    parser.add_argument("--coverage", metavar="FIGURE", help="run the wall sweep and save a Matplotlib plot")
    args = parser.parse_args()
    print("RayTracing", rt.__version__, rt._core.__file__, "NumPy", np.__version__)
    paths()
    interfaces()
    aperture()
    responses()
    if args.timing:
        timing()
    if args.viz:
        plots()
    if args.coverage:
        coverage(args.coverage)
