"""Compare a complex measurement or full-wave CSV against an exported link.

The caller supplies calibrated, co-referenced spectra in the exp(-i omega t)
convention. No frequency interpolation, alignment or gain fitting is performed.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import raytracing as rt


def _read_reference(path, quantity):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        if next(reader, None) != ["frequency_hz", "real", "imag"]:
            raise ValueError("Expected the CSV header frequency_hz,real,imag")
        frequencies, samples = [], []
        for row in reader:
            try:
                frequency, real, imag = map(float, row)
            except ValueError as exc:
                raise ValueError(f"Expected three numbers on CSV line {reader.line_num}") from exc
            frequencies.append(frequency)
            samples.append(complex(real, imag))
    return rt.FrequencyResponse(frequencies, samples, output=quantity)


def _digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _delay_metrics(cir, threshold):
    power = np.abs(cir.samples)**2
    mask = (power > 0) & (power >= threshold)
    if not mask.any():
        return {"first_arrival_s": None, "rms_delay_spread_s": None}
    t, p = cir.delay_s[mask], power[mask]
    mean = np.average(t, weights=p)
    return {"first_arrival_s": float(t[0]),
            "rms_delay_spread_s": float(np.sqrt(np.average((t - mean)**2, weights=p)))}


def compare(reference_csv, simulation_npz, *, quantity="matched_port", reference_plane=None,
            window="hann", time_origin_s=0.0, floor_db=-40.0, nfft=None):
    """Return spectral errors and sampled delay statistics with a common power gate."""
    if not np.isfinite(floor_db) or floor_db > 0:
        raise ValueError("The power gate in dB must be finite and nonpositive")
    reference_csv, simulation_npz = Path(reference_csv), Path(simulation_npz)
    ref = _read_reference(reference_csv, quantity)
    sim = rt.FrequencyResponse.load(simulation_npz)
    if quantity not in ("matched_port", "field") or sim.output != quantity:
        raise ValueError(f"CSV quantity {quantity!r} is incompatible with {sim.output!r}")
    plane = sim.metadata.get("reference_planes")
    if reference_plane is not None and plane is not None and plane != reference_plane:
        raise ValueError(f"Reference-plane labels differ. The archive declares {plane!r}")
    if sim.metadata["phasor"] != ref.metadata["phasor"]:
        raise ValueError("Expected the exp(-i omega t) phasor convention")
    if not np.array_equal(sim.frequencies_hz, ref.frequencies_hz):
        raise ValueError("CSV and simulation must have exactly the same frequency grid")

    opts = dict(time_origin_s=time_origin_s, window=window, nfft=nfft, alias="raise")
    actual, predicted = ref.to_cir(**opts), sim.to_cir(**opts)
    peak_power = max(np.max(abs(actual.samples)), np.max(abs(predicted.samples)))**2
    gate = peak_power * 10**(floor_db / 10)
    observed = _delay_metrics(actual, gate)
    modeled = _delay_metrics(predicted, gate)
    difference = {key: modeled[key] - value if value is not None and modeled[key] is not None else None
                  for key, value in observed.items()}

    f = ref.frequencies_hz
    error = abs(sim.values - ref.values)
    ref_norm = np.linalg.norm(ref.values)
    return {
        "schema": 1, "quantity": quantity, "units": ref.units, "phasor": ref.metadata["phasor"],
        "reference_planes": plane or reference_plane, "plane_label_checked": (
            reference_plane is not None and plane is not None),
        "reference_sha256": _digest(reference_csv), "simulation_sha256": _digest(simulation_npz),
        "solver_version": sim.metadata["solver_version"], "backend": sim.backend,
        "warnings": list(sim.warnings),
        "grid": {"tones": len(f), "first_hz": float(f[0]), "last_hz": float(f[-1]),
                 "reference_hz": float(actual.reference_hz), "nfft": len(actual.samples),
                 "window": window, "time_origin_s": time_origin_s, "sample_period_s": actual.sample_period_s,
                 "period_s": actual.sample_period_s * len(actual.samples)},
        "complex_error": {
            "absolute_rms": float(np.sqrt(np.mean(error**2))), "absolute_max": float(error.max()),
            "worst_frequency_hz": float(f[np.argmax(error)]),
            "relative_l2": float(np.linalg.norm(error) / ref_norm) if ref_norm else None,
        },
        "delay": {"floor_db": floor_db, "power_threshold": float(gate),
                  "reference": observed, "simulation": modeled, "simulation_minus_reference": difference},
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference_csv", type=Path)
    parser.add_argument("simulation_npz", type=Path)
    parser.add_argument("--quantity", choices=("matched_port", "field"), default="matched_port")
    parser.add_argument("--reference-plane", help="check the reference-plane label when the archive supplies one")
    parser.add_argument("--window", choices=("rectangular", "hann", "hamming", "blackman"), default="hann")
    parser.add_argument("--time-origin-s", type=float, default=0.0)
    parser.add_argument("--floor-db", type=float, default=-40, help="power gate relative to the larger CIR peak")
    parser.add_argument("--nfft", type=int)
    parser.add_argument("--output", type=Path, help="write JSON here instead of stdout")
    options = vars(parser.parse_args(argv))
    output = options.pop("output")
    try:
        report = json.dumps(compare(**options), allow_nan=False, indent=2)
        if output is None:
            print(report)
        else:
            if output.resolve() in (options["reference_csv"].resolve(), options["simulation_npz"].resolve()):
                raise ValueError("Choose a report path distinct from both inputs")
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_text(report + "\n", encoding="utf-8")
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
