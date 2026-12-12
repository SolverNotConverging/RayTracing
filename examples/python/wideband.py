"""A blocked communications link with a side-wall reflection and screen edges."""
import argparse

import numpy as np
import raytracing as rt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="open the optional interactive figures")
    parser.add_argument("--save", metavar="PATH", help="save the spectral response as an NPZ archive")
    args = parser.parse_args()

    scene = rt.Scene()
    scene.add(rt.Rectangle([1, 0, 0], [0, 1, 0], [0, 0, 1], 0.25, 0.4))
    scene.add(rt.Rectangle([1, 1.4, 0], [1, 0, 0], [0, 0, 1], 1.5, 1))
    tx, rx = rt.Transmitter([0, 0, 0]), rt.Receiver([2, 0, 0])
    compiled = rt.compile_scene(scene)
    paths = compiled.find_paths(tx.position, rx.position, max_reflections=1, max_diffractions=1)
    tones = 10e9 + (np.arange(256) - 128) * 4e6
    channel = rt.evaluate(paths, tx, rx, tones, output="matched_port")
    for row in sorted(channel.path_table(), key=lambda r: r["delay_s"]):
        print(f"{row['kind']:12} {row['delay_s'] * 1e9:8.3f} ns  {row['coefficient']:.5g}")
    for warning in channel.warnings:
        print(warning)

    # This is one band-limited realization with a relative -40 dB gate.
    cir = channel.to_cir(reference_hz=10e9, window="hann", nfft=1024)
    profile = cir.power_delay_profile(relative_floor_db=-40)
    print(f"RMS delay spread {profile.rms_delay_spread_s * 1e9:.3f} ns")
    if args.save:
        channel.save(args.save)
    if args.plot:
        import matplotlib.pyplot as plt

        rt.plot_channel(channel, nfft=1024)
        rt.plot_pdp(profile)
        rt.inspect_paths(channel)
        plt.show()


if __name__ == "__main__":
    main()
