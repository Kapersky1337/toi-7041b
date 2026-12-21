"""Produce the held-out scorecard, phase-folded TESS curve and future observing table."""

import csv
import json

import numpy as np
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time

from timing import (
    EXOFOP,
    JD,
    MIN,
    PAPER,
    REF,
    ROOT,
    TEST,
    TRAIN,
    best,
    clock,
    events,
    fit,
    profile,
    template,
)

SPOC = (3160.389491503641, 9.697249828279073)
DVT = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2018206190142-s0001-s0096-0000000201175570-01071_dvt.fits"
SOURCES = {
    "discovery": "https://doi.org/10.3847/1538-3881/ad9a87",
    "open_paper": "https://arxiv.org/abs/2410.11037",
    "archive": "https://exoplanetarchive.ipac.caltech.edu/overview/TOI-7041",
    "exofop": "https://exofop.ipac.caltech.edu/tess/target.php?id=201175570",
    "spoc96": DVT,
    "qlp": "https://archive.stsci.edu/hlsp/qlp",
    "tess": "https://archive.stsci.edu/missions-and-data/tess",
}


def fold(es, mid, p, duration, depth):
    """Weighted 30-min bins around measured test phase. Remove only fitted local trends."""
    points = []
    for e in es:
        phase = e.t - (mid + (e.cycle - REF) * p)
        transit = -depth * template(phase, duration)
        trend = e.q @ (e.q.T @ ((e.y - transit) * e.w)) / e.w
        points.extend(zip(24 * phase, e.y - trend, transit, e.w**2))
    hour, flux, model, w = np.array(points).T
    curve = []
    for center in np.arange(-27.75, 28, 0.5):
        m = abs(hour - center) < 0.25
        if m.any():
            curve.append(
                [
                    float(center),
                    *[round(float(np.average(x[m], weights=w[m])), 1) for x in (flux, model)],
                ]
            )
    return curve


def utc(bjd):
    """Invert BJD_TDB ≈ JD_TDB + Earth barycentric light time for a geocentric observer."""
    target = SkyCoord(357.8021716 * u.deg, -50.8698618 * u.deg, frame="icrs")

    def delay(t):
        earth = get_body_barycentric("earth", t, ephemeris="builtin")
        return earth.dot(target.cartesian) / c

    original = Time(bjd, format="jd", scale="tdb")
    t = original
    for _ in range(3):
        t = original - delay(t)
    assert abs((t + delay(t) - original).sec) < 0.01
    return (t.utc + 30 * u.s).isot[:16].replace("T", " ") + " UTC"


def sector_jackknife(es):
    sectors = sorted({e.sector for e in es})
    return np.array([fit([e for e in es if e.sector != s]) for s in sectors])


def scatter(values):
    values = np.asarray(values)
    return float(np.sqrt((len(values) - 1) * np.var(values)))


def future(new, jackknife):
    rows = []
    for n in range(128, 167):
        t = clock(new, n) + JD
        refits = jackknife[:, 0] + n * jackknife[:, 1]
        rows.append(
            {
                "cycle": n,
                "bjd_tdb": round(float(t), 6),
                "geocentric_utc": utc(t),
                "jackknife_min": round(scatter(refits) * MIN, 1),
                "max_omission_min": round(float(np.max(abs(refits - clock(new, n))) * MIN), 1),
            }
        )
    return rows


def held_out(train, es):
    _t0, p, duration, _train_depth = train
    n = np.array([e.cycle for e in es])
    count = len(es)
    grid, ab = profile(es, p, duration)
    delay, depth = best(grid, ab)
    mid = clock(PAPER, REF) + delay
    # For an individual event the period cancels. Scan relative to that event's paper date.
    individual, depths = best(*profile(es, PAPER[1], duration), np.eye(count))
    measured = clock(PAPER, n) + individual
    clocks = {"discovery": PAPER, "exofop": EXOFOP, "spoc96": SPOC, "prediction": train}
    errors = {k: (clock(v, n) - measured) * MIN for k, v in clocks.items()}
    shifts = {
        k + "_minutes": round(float((clock(v, REF) - mid) * MIN), 2) for k, v in clocks.items()
    }
    rng = np.random.default_rng(1)
    draws = rng.multinomial(count, np.ones(count) / count, 4096)
    lags = (
        np.concatenate([best(grid, ab, block)[0] for block in np.array_split(draws, 32)]) * MIN
    )
    phases = best(grid, ab, np.array([[e.sector == sec for e in es] for sec in TEST], float))[0]
    records = [
        dict(
            sector=e.sector,
            cycle=e.cycle,
            measured_bjd=round(float(measured[i] + JD), 7),
            depth_ppm=round(float(depths[i]), 1),
            **{k + "_minutes": round(float(err[i]), 2) for k, err in errors.items()},
        )
        for i, e in enumerate(es)
    ]
    test = dict(
        sectors=TEST,
        cycles=n.tolist(),
        reference_cycle=REF,
        observed_bjd=round(float(mid + JD), 7),
        **shifts,
        depth_ppm=round(float(depth), 1),
        bootstrap_minutes=np.percentile(lags, [2.5, 97.5]).round(1).tolist(),
        bootstrap_reference="Test phase minus discovery phase at cycle 107. 4,096 event resamples.",
        sector_lags_minutes=(phases * MIN).round(2).tolist(),
        median_abs_minutes={k: round(float(np.median(abs(v))), 2) for k, v in errors.items()},
        mean_abs_minutes={k: round(float(np.mean(abs(v))), 2) for k, v in errors.items()},
        events=records,
    )
    return test, fold(es, mid, p, duration, depth)


def write_table(filename, rows):
    with (ROOT / filename).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def build():
    es = events(TRAIN)
    train = fit(es)
    unseen = events(TEST, test=True)
    test, curve = held_out(train, unseen)
    combined = es + unseen
    updated = fit(combined)
    jackknife = sector_jackknife(combined)
    forecast = future(updated, jackknife)
    refit = {
        "period_days": round(float(updated[1]), 9),
        "epoch_bjd": round(float(updated[0] + JD), 8),
        "duration_hours": round(float(updated[2] * 24), 3),
        "sector_jackknife_period_sec": round(scatter(jackknife[:, 1]) * 86400, 2),
        "sector_jackknife_epoch_min": round(scatter(jackknife[:, 0]) * MIN, 1),
        "forecast": forecast[:6],
    }
    output = {
        "planet": "TOI-7041 b",
        "tic": 201175570,
        "author": "Zeel Patel",
        "period_days": round(float(train[1]), 9),
        "epoch_bjd": round(float(train[0] + JD), 8),
        "duration_hours": round(float(train[2] * 24), 3),
        "training_depth_ppm": round(float(train[3]), 1),
        "discovery_period_days": PAPER[1],
        "exofop_period_days": EXOFOP[1],
        "spoc96_period_days": SPOC[1],
        "training_sectors": TRAIN,
        "training_cycles": [e.cycle for e in es],
        "test": test,
        "time_system": "BJD_TDB. Signed offsets are prediction minus measurement.",
        "curve_units": ["hours from fitted stack center", "relative flux ppm", "template ppm"],
        "curve": curve,
        "refit": refit,
        "sources": SOURCES,
    }
    write_table("forecast.csv", forecast)
    write_table("events.csv", test["events"])
    (ROOT / "result.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"test": test, "refit": refit}, indent=2))
    return output


if __name__ == "__main__":
    build()
