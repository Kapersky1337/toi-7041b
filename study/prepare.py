"""Condense public TESS photometry. Usage: python prepare.py PATH_TO_FITS."""

import csv
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
TIC = 201175570
SECTORS = [1, 2, 28, 29, 68, 69, 95, 96, 103, 104, 106]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def condense(path, sector):
    with fits.open(path) as hdu:
        hdr, table = hdu[0].header, hdu[1]
        assert (hdr["SECTOR"], hdr["TICID"]) == (sector, TIC)
        assert table.header["BJDREFI"] == 2457000 and table.header["TIMESYS"] == "TDB"
        primary, check = (
            ("SAP_FLUX", "KSPSAP_FLUX") if sector < 30 else ("PDCSAP_FLUX", "SAP_FLUX")
        )
        t, y, z, q = [table.data[c].astype("d") for c in ["TIME", primary, check, "QUALITY"]]
    mask = (q == 0) & np.isfinite(t + y + z) & (y > 0) & (z > 0)
    t, y, z = t[mask], y[mask], z[mask]
    y = 1e6 * (y / np.median(y) - 1)
    z = 1e6 * (z / np.median(z) - 1)
    minutes = 30 if sector < 3 else (10 if sector < 30 else 2)
    if "_fast-lc" in path.name:
        minutes = 1 / 3
    # Reject only extreme cadences or anomalies. A 700 ppm transit is below this by >10x.
    keep = abs(y) < 12000
    if sector >= 68:
        # Uncorrected SPOC SAP can have large level variations. Record it for sensitivity only.
        keep = abs(y) < 10000
    t, y, z = t[keep], y[keep], z[keep]
    assert np.all(np.diff(t) > 0)
    _, idx, n = np.unique(np.floor(96 * t), return_index=True, return_counts=True)

    def avg(x):
        return np.add.reduceat(x, idx) / n

    for ti, yi, zi, ni in zip(avg(t), avg(y), avg(z), n):
        yield sector, f"{ti:.8f}", f"{yi:.3f}", f"{zi:.3f}", round(int(ni) * minutes, 5)


def main(folder, manifest="sources.json", output="photometry.csv"):
    folder.mkdir(exist_ok=True, parents=True)
    items = json.loads((ROOT / manifest).read_text())
    assert [item["sector"] for item in items] == (
        SECTORS if output == "photometry.csv" else [103, 104, 106]
    )
    rows = []
    for item in items:
        path = folder / item["filename"]
        if not path.exists():
            with urllib.request.urlopen(item["url"], timeout=90) as response:
                path.write_bytes(response.read())
        if digest(path) != item["sha256"]:
            raise RuntimeError(
                f"{path} differs from the analyzed file. Check data release and source URL."
            )
        rows.extend(condense(path, item["sector"]))
    with (ROOT / output).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["sector", "btjd", "flux_ppm", "comparison_ppm", "minutes"])
        writer.writerows(rows)
    print(len(rows), "bins", digest(ROOT / output))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
    main(Path(sys.argv[1]), "fast.json", "fast.csv")
