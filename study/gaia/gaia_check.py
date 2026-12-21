"""TOI-7041 b. Check four fixed transit clocks with Gaia DR4 G-band visits."""

import argparse
import ast
import csv
import hashlib
import io
import json
import urllib.request
from pathlib import Path

import numpy as np
from astropy.time import Time

DR4 = "6522218077352242816"
URL = (
    "https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_PHOTOMETRY"
    f"&ID={DR4}&RELEASE=Gaia+DR4&LINKING_PARAMETER=SOURCE_ID"
    "&FORMAT=CSV&DATA_STRUCTURE=DATAMODEL_STANDARD"
)
CLOCKS = {
    "refit_22_windows": (2460160.36265168, 9.697933766),
    "discovery": (2460160.393, 9.691),
    "exofop": (2460160.362835, 9.69946657672456),
    "spoc96": (2460160.389491503641, 9.697249828279073),
}
DURATION_H = 15.794


def read_gaia(blob):
    rows = sorted(
        csv.DictReader(io.StringIO(blob.decode())), key=lambda r: r["transit_id"]
    )
    assert rows and {r["source_id"] for r in rows} == {DR4}
    assert len(rows) == len({r["transit_id"] for r in rows})
    raw = np.array([float(r["g_obs_time"]) for r in rows])
    t = Time(2455197.5, raw, format="jd", scale="tcb").tdb.jd
    y = np.array([float(r["g_flux"]) for r in rows])
    n = np.array([int(r["g_n_obs"]) for r in rows])
    flags = np.array([ast.literal_eval(r["phot_ccd_proc_flags"]) for r in rows])
    assert flags.shape == (len(rows), 12)
    # The Sky Mapper and BP/RP do not contribute to G. Keep AF1 through AF9.
    ok = ((flags[:, 1:10] & 0x1C0) == 0).all(axis=1)
    assert np.all(np.isfinite(t + y) & (y > 0) & (n >= 8))
    order = np.argsort(t)
    return t[order], y[order], ok[order]


def offsets(t, clock):
    epoch, period = clock
    cycles = np.rint((t - epoch) / period).astype(int)
    return cycles, (t - epoch - cycles * period) * 24


def contrast(y, inside):
    return (y[~inside].mean() - y[inside].mean()) * 1e6 / np.median(y)


def phase_control(t, y, clock, threshold, duration=DURATION_H):
    """Exact fraction of orbital phase yielding at least the nominal mean drop."""
    period = clock[1] * 24
    _, phase = offsets(t, clock)
    # The in-window sample changes only at entry/exit of an individual visit.
    edges = np.r_[phase - duration / 2, phase + duration / 2] % period
    cuts = np.unique(np.r_[0.0, edges, period])
    delta = np.diff(cuts)
    shifts = cuts[:-1] + delta / 2
    rel = (phase[:, None] - shifts + period / 2) % period - period / 2
    mask = abs(rel) <= duration / 2
    valid = mask.any(axis=0) & (~mask).any(axis=0)
    values = np.array([contrast(y, col) for col in mask[:, valid].T])
    width = delta[valid]
    return {
        "phase_fraction_covered": round(float(width.sum() / period), 6),
        "phase_fraction_drop_at_least_nominal": round(
            float(width[values >= threshold - 1e-6].sum() / width.sum()), 6
        ),
    }


def assess(t, y, clock, duration=DURATION_H):
    cycles, dt = offsets(t, clock)
    inside = abs(dt) <= duration / 2
    drop = contrast(y, inside)
    med = (np.median(y[~inside]) - np.median(y[inside])) * 1e6 / np.median(y)
    deletion = []
    for c in np.unique(cycles[inside]):
        keep = cycles != c
        deletion.append(contrast(y[keep], inside[keep]))
    return {
        "visits": len(y),
        "inside": int(inside.sum()),
        "cycles_inside": [int(c) for c in np.unique(cycles[inside])],
        "mean_drop_ppm": round(float(drop), 1),
        "median_drop_ppm": round(float(med), 1),
        "omit_one_cycle_range_ppm": [
            round(float(v), 1) for v in (min(deletion), max(deletion))
        ],
        **phase_control(t, y, clock, drop, duration),
    }


def overlap(t, y, good, study):
    sector, btjd, ppm, _, minutes = np.loadtxt(
        study / "photometry.csv", skiprows=1, delimiter=","
    ).T
    times = 2457000 + btjd
    # Match only by observation times, within half of a nominal TESS bin.
    idx = np.array([np.argmin(abs(times - x)) for x in t])
    matched = abs(t - times[idx]) * 1440 <= minutes[idx] / 2
    assert good[matched].all()
    ii = idx[matched]
    assert len(ii) == 4 and (sector[ii] == 1).all() and (minutes[ii] == 30).all()
    comparisons = {}
    for name, clock in CLOCKS.items():
        cycles, dt = offsets(t[matched], clock)
        assert np.all(cycles == -188)
        comparisons[name] = {
            "hours_from_predicted_center": [round(float(v), 3) for v in dt],
            "inside": [bool(v) for v in abs(dt) <= DURATION_H / 2],
        }
    return {
        "cycle": -188,
        "tess_sector": 1,
        "clocks": comparisons,
        "max_difference_minutes": round(
            float(abs(t[matched] - times[ii]).max() * 1440), 2
        ),
        "gaia_G_ppm_relative_to_good_median": [
            round(float(v)) for v in (y[matched] / np.median(y[good]) - 1) * 1e6
        ],
        "tess_QLP_ppm_relative_to_sector_median": [round(float(v)) for v in ppm[ii]],
        "last_minus_first_three_ppm": {
            "gaia": round(
                float(
                    (y[matched][-1] - y[matched][:-1].mean()) * 1e6 / np.median(y[good])
                ),
                1,
            ),
            "tess": round(float(ppm[ii][-1] - ppm[ii][:-1].mean()), 1),
        },
    }


def run(blob, study):
    t, y, ok = read_gaia(blob)
    refit = json.loads((study / "result.json").read_text())["refit"]
    assert (refit["epoch_bjd"], refit["period_days"]) == CLOCKS["refit_22_windows"]
    assert refit["duration_hours"] == DURATION_H
    # Several Gaia records share a time to better than one minute.
    # Treat each such group as one observation for a sensitivity run.
    split = np.where(np.diff(t[ok]) > 1.0 / 1440)[0] + 1
    tc, yc = [
        np.array([group.mean() for group in np.split(a[ok], split)]) for a in (t, y)
    ]
    return {
        "target": "TOI-7041 b",
        "source": "ESA/Gaia/DPAC DR4",
        "source_id": DR4,
        "url": URL,
        "sha256": hashlib.sha256(blob).hexdigest(),
        "original_retrieval_date_utc": "2026-12-21",
        "range_bjd_tdb": [round(float(t.min()), 6), round(float(t.max()), 6)],
        "fixed_duration_hours": DURATION_H,
        "accepted": {k: assess(t[ok], y[ok], v) for k, v in CLOCKS.items()},
        "all_valid": {k: assess(t, y, v) for k, v in CLOCKS.items()},
        "accepted_before_first_tess_sector": assess(
            t[ok & (t < 2458325)], y[ok & (t < 2458325)], CLOCKS["refit_22_windows"]
        ),
        "group_within_one_minute": assess(tc, yc, CLOCKS["refit_22_windows"]),
        "same_event": overlap(t, y, ok, study),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "study", type=Path, help="Directory with result.json and photometry.csv"
    )
    parser.add_argument("--csv", type=Path, help="Existing unmodified ESA DataLink CSV")
    args = parser.parse_args()
    if args.csv:
        blob = args.csv.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=180) as response:
            blob = response.read()
    print(json.dumps(run(blob, args.study), indent=2))


if __name__ == "__main__":
    main()
