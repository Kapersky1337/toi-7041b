"""Recompute results, exercise controls and audit the public comparison file."""

import argparse
import hashlib
import io
import urllib.request
from dataclasses import replace

import numpy as np
from astropy.io import fits

from report import DVT, SPOC, build, write_table
from timing import (
    EXOFOP,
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

DVT_HASH = "8021f85d98ddd8b0f42fc2f51787ee95c0d8eecf857fbaf2a1331c06b9bc4497"


def check_product():
    with urllib.request.urlopen(DVT, timeout=90) as stream:
        data = stream.read()
    assert hashlib.sha256(data).hexdigest() == DVT_HASH
    with fits.open(io.BytesIO(data)) as hdus:
        hdr = hdus[0].header
        assert hdr["TICID"] == 201175570 and hdr["TSTOP"] < 3934
        assert hdr["DATE"] == "2026-04-27"
        model = hdus["TCE_1"].header
        assert (model["TEPOCH"], model["TPERIOD"]) == SPOC
    print("SPOC sector 1–96 TCE_1 source, timing and input cutoff verified.")


def inject(es):
    # Exact artificial clock with a different shift, a local quadratic and the real gaps.
    p = 9.6965
    center = clock(PAPER, REF) - 454 / MIN
    augmented = []
    for e in es:
        x = e.t - (center + (e.cycle - REF) * p)
        y = 130.2 - 70 * x + 200 * x * x - 640 * template(x, 0.66)
        augmented.append(replace(e, y=y))
    lag, depth = best(*profile(augmented, p, 0.66))
    np.testing.assert_allclose([lag * MIN, depth], [-454, 640], atol=1e-5)


def challenge(train, label, limb=0.5, **kwargs):
    es = events(TEST, test=True, **kwargs)
    phase, depth = best(*profile(es, train[1], train[2], limb))
    offsets, _ = best(*profile(es, PAPER[1], train[2], limb), np.eye(len(es)))
    n = np.array([e.cycle for e in es])
    observed = clock(PAPER, n) + offsets

    def median_error(model):
        return round(float(np.median(abs(clock(model, n) - observed)) * MIN), 2)

    return {
        "check": label,
        "events": len(es),
        "stacked_lag_min": round(float(phase) * MIN),
        "depth_ppm": round(float(depth), 1),
        "median_discovery_min": median_error(PAPER),
        "median_exofop_min": median_error(EXOFOP),
        "median_spoc96_min": median_error(SPOC),
        "median_training_min": median_error(train),
    }


def audit():
    for file, expected in [
        ("photometry.csv", "0279fcbfe849398295f24893f9e9bf09cd4f3f4264ca66bd051f4fc1d94df7bd"),
        ("fast.csv", "97c9a7f966d68bee5f8101b7d216473944325e799d22356554f64aeedfb4d593"),
    ]:
        assert hashlib.sha256((ROOT / file).read_bytes()).hexdigest() == expected
    es = events(TRAIN)
    test = events(TEST, test=True)
    assert max(e.t.max() for e in es) < min(e.t.min() for e in test)
    assert len(es) == 15 and [e.cycle for e in test] == [103, 104, 106, 107, 111, 112, 113]
    inject(test)
    train = fit(es)
    np.testing.assert_allclose(
        train[:3], [3160.3651773, 9.697961156, 15.78 / 24], rtol=0, atol=0.0001
    )
    output = build()
    result = output["test"]
    assert abs(result["discovery_minutes"] + 1014) <= 2
    assert abs(result["prediction_minutes"] - 18.51) < 2
    assert result["bootstrap_minutes"] == [998.0, 1056.0]
    assert output["refit"]["forecast"][0]["geocentric_utc"] == "2026-12-27 04:47 UTC"
    n = np.array(result["cycles"])
    bjd = np.array([r["measured_bjd"] for r in result["events"]])
    errors = {}
    for name, epoch in [
        ("discovery", PAPER),
        ("exofop", EXOFOP),
        ("spoc96", SPOC),
        ("prediction", train),
    ]:
        err = (2457000 + epoch[0] + epoch[1] * n - bjd) * MIN
        np.testing.assert_allclose(
            err, [r[name + "_minutes"] for r in result["events"]], atol=0.01
        )
        np.testing.assert_allclose(
            np.median(abs(err)), result["median_abs_minutes"][name], atol=0.01
        )
        errors[name] = abs(err)
    assert (errors["prediction"] < errors["spoc96"]).sum() == 5
    assert (errors["prediction"] < errors["exofop"]).all()
    assert (errors["prediction"] < errors["discovery"]).all()
    rows = [
        challenge(train, "Primary"),
        challenge(train, "Linear baseline", degree=1),
        challenge(train, "2.5-day half-window", half_width=2.5),
        challenge(train, "Weak limb darkening", limb=0.2),
        challenge(train, "Strong limb darkening", limb=0.8),
        challenge(train, "Uncorrected 120 s SAP", comparison=True),
        challenge(train, "20 s PDCSAP", data="fast.csv"),
    ]
    write_table("sensitivity.csv", rows)
    omissions = []
    for s in TRAIN:
        fitted = fit([e for e in es if e.sector != s])
        delta = (clock(fitted, REF) - clock(train, REF)) * MIN
        omissions.append({"omitted_sector": s, "prediction_shift_min": round(float(delta), 2)})
    write_table("omissions.csv", omissions)
    # The nonparametric interval describes this sample's variability, conditional on the fit.
    draws = np.random.default_rng(12).integers(0, 7, (20000, 7))
    diff = np.median(errors["spoc96"][draws], axis=1) - np.median(
        errors["prediction"][draws], axis=1
    )
    print(
        "Paired bootstrap difference in medians in min, percentile interval:",
        np.percentile(diff, [2.5, 97.5]).round(1),
    )
    print("Verified source hashes, split, synthetic clock, offsets, medians and UTC forecast.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--online", action="store_true", help="also download 22 MB SPOC validation FITS"
    )
    if parser.parse_args().online:
        check_product()
    audit()
