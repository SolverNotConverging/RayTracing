"""Black-box and numerical tests with an installed raytracing package."""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
import raytracing as rt


SCRIPT = Path(__file__).resolve().parents[2] / "benchmarks" / "compare_channel.py"
SPEC = importlib.util.spec_from_file_location("compare_channel", SCRIPT)
tool = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(tool)

FREQ = 10e9 + (np.arange(32) - 16) * 1e6
DT = 1 / (len(FREQ) * 1e6)


def arrival(index):
    return np.exp(2j * np.pi * (FREQ - 10e9) * DT * index)


def files(tmp_path, reference, simulated, *, grid=FREQ):
    csv_path, npz_path = tmp_path / "reference.csv", tmp_path / "sim.npz"
    np.savetxt(csv_path, np.column_stack([grid, reference.real, reference.imag]), delimiter=",",
               header="frequency_hz,real,imag", comments="")
    rt.FrequencyResponse(FREQ, simulated, metadata={"reference_planes": "port faces"}).save(npz_path)
    return csv_path, npz_path


def test_cli_outside_source_tree(tmp_path):
    response = arrival(6) + 0.75j * arrival(18)
    reference, model = files(tmp_path, response, response)
    report = tmp_path / "checks" / "report.json"
    subprocess.run([sys.executable, SCRIPT, reference, model, "--reference-plane", "port faces",
                    "--output", report, "--nfft", "64", "--time-origin-s", "1e-7"],
                   cwd=tmp_path, check=True)
    data = json.loads(report.read_text(encoding="utf-8"))
    assert data["plane_label_checked"] and data["grid"]["window"] == "hann"
    assert data["grid"]["sample_period_s"] == pytest.approx(DT / 2)
    assert data["complex_error"]["relative_l2"] == 0
    assert data["delay"]["simulation_minus_reference"]["first_arrival_s"] == 0


def test_phase_scale_and_delay_differences_are_retained(tmp_path):
    ref, sim = arrival(4), 2j * arrival(6) + 2 * arrival(14)
    data = tool.compare(*files(tmp_path, ref, sim), window="rectangular")
    metrics = data["complex_error"]
    # Distinct orthogonal bins with squared amplitudes 1, 4, 4.
    assert metrics["relative_l2"] == pytest.approx(3)
    assert metrics["absolute_rms"] == pytest.approx(3)
    delta = data["delay"]["simulation_minus_reference"]
    assert delta["first_arrival_s"] == pytest.approx(2 * DT)
    assert delta["rms_delay_spread_s"] == pytest.approx(4 * DT)
    data = tool.compare(*files(tmp_path, ref, 1j * ref))
    assert data["complex_error"]["relative_l2"] == pytest.approx(np.sqrt(2))


def test_shared_gate_missing_arrivals_and_zero_reference(tmp_path):
    data = tool.compare(*files(tmp_path, arrival(5), 0.001 * arrival(5)), window="rectangular")
    assert data["delay"]["simulation"]["first_arrival_s"] is None
    data = tool.compare(*files(tmp_path, np.zeros(len(FREQ)), arrival(5)), window="rectangular")
    assert data["complex_error"]["relative_l2"] is None
    assert data["complex_error"]["absolute_rms"] == pytest.approx(1)
    assert data["delay"]["simulation_minus_reference"]["rms_delay_spread_s"] is None
    json.dumps(data, allow_nan=False)


def test_incompatible_grids_physical_quantities_and_invalid_csv(tmp_path):
    ref = arrival(5)
    paths = files(tmp_path, ref, ref, grid=FREQ + 1)
    with pytest.raises(ValueError, match="frequency grid"):
        tool.compare(*paths)
    with pytest.raises(ValueError, match="quantity"):
        tool.compare(*paths, quantity="field")
    with pytest.raises(ValueError, match="plane labels"):
        tool.compare(*paths, reference_plane="other plane")
    paths[0].write_text("frequency_hz,real,imag\n1e10,nan,1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="non-finite"):
        tool.compare(*paths)
    paths[0].write_text("frequency_hz,real,imag\n1,2\n", encoding="utf-8")
    with pytest.raises(ValueError, match="line 2"):
        tool.compare(*paths)
