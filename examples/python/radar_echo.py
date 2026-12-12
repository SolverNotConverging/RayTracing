"""Matched pulse and coherent Doppler processing of a translating point target."""
import argparse

import numpy as np
import raytracing as rt
from raytracing import radar


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="open optional Matplotlib figures")
    args = parser.parse_args()

    scene = rt.compile_scene(rt.Scene())
    tx, rx = rt.Transmitter([0, 0, 0]), rt.Receiver([0, 0, 0])
    carrier = 10e9
    tones = carrier + (np.arange(128) - 64) * 5e6
    times = np.arange(32) * 0.5e-3
    speed = 125 * rt.SPEED_OF_LIGHT / (2 * carrier)
    target = radar.PointTarget.from_rcs([6, 0, 0], rcs_m2=1.0, phase_rad=np.pi / 4,
                                        velocity_m_per_s=[-speed, 0, 0], target_id="moving")
    records = list(radar.snapshots(scene, tx, rx, target, tones, times))
    impulses = [r.received.to_cir(reference_hz=carrier, normalization="convolution") for r in records]
    # The transmitted complex baseband sequence is sampled on the CIR time grid.
    code = [1, 1, 1, -1, -1, 1, -1]
    pulses = [radar.pulse(cir, code) for cir in impulses]
    data = radar.range_doppler(pulses, times)
    i, j = np.unravel_index(np.argmax(abs(data.values)), data.values.shape)
    print(f"Peak equivalent range {data.delay_s[j] * rt.SPEED_OF_LIGHT / 2:.3f} m")
    print(f"Peak Doppler {data.doppler_hz[i]:.2f} Hz, positive approaching")
    if args.plot:
        import matplotlib.pyplot as plt

        rt.plot_radar(records[0])
        rt.plot_pulse(pulses[0])
        rt.plot_range_doppler(data, monostatic=True)
        plt.show()


if __name__ == "__main__":
    main()
