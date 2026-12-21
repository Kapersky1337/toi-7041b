"""Independent verification with a dense phase grid and a noiseless injection."""

import argparse
import json
import urllib.request
from pathlib import Path

import numpy as np

from gaia_check import CLOCKS, DURATION_H, URL, assess, read_gaia, run

HERE = Path(__file__).resolve().parent


def check(t, y, clock, result):
    epoch, p = clock
    # Fold on fractional cycles, independently of the breakpoint implementation.
    ph = ((t - epoch) / p) % 1.0
    half = DURATION_H / (48 * p)
    grid = 131072
    ge = 0
    valid = 0
    nominal = (ph <= half) | (ph >= 1 - half)
    threshold = (y[~nominal].mean() - y[nominal].mean()) * 1e6 / np.median(y)
    assert round(float(threshold), 1) == result["mean_drop_ppm"]
    for start in range(0, grid, 2048):
        diff = abs(ph[:, None] - np.arange(start, start + 2048) / grid)
        inside = (diff <= half) | (diff >= 1 - half)
        counts = inside.sum(axis=0)
        ok = (counts > 0) & (counts < len(y))
        sums = np.where(inside, y[:, None], 0).sum(axis=0)[ok]
        drop = (
            ((y.sum() - sums) / (len(y) - counts[ok]) - sums / counts[ok])
            * 1e6
            / np.median(y)
        )
        ge += int((drop >= threshold - 1e-6).sum())
        valid += int(ok.sum())
    assert abs(ge / valid - result["phase_fraction_drop_at_least_nominal"]) < 0.001


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    if args.csv:
        data = args.csv.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=180) as response:
            data = response.read()
    result = json.loads((HERE / "gaia_result.json").read_text())
    assert run(data, args.study) == result
    t, y, ok = read_gaia(data)
    assert (len(t), int(ok.sum())) == (187, 135)
    for name, clock in CLOCKS.items():
        check(t[ok], y[ok], clock, result["accepted"][name])
    clock = CLOCKS["refit_22_windows"]
    phase = ((t[ok] - clock[0]) / clock[1] + 0.5) % 1 - 0.5
    inside = abs(phase) <= DURATION_H / (48 * clock[1])
    assert inside.sum() == 11
    flux = 1e6 - 650 * inside.astype(float)
    synthetic = assess(t[ok], flux, clock)
    assert synthetic["mean_drop_ppm"] == synthetic["median_drop_ppm"] == 650.0
    print(
        "Verified the source digest, all reported values, four phase controls and the 650 ppm injection."
    )


if __name__ == "__main__":
    main()
