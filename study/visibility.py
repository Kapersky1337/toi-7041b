"""Offline geometric check for a pair of sites to capture both edges of a transit."""

import csv
import json
from itertools import product

import numpy as np
from astropy import units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body, get_sun
from astropy.time import Time
from astropy.utils import iers

from report import write_table
from timing import ROOT

# Las Cumbres Observatory https://lco.global/observatory/sites/
SITES = {
    "Siding Spring": (149.071, -31.2733, 1116),
    "Sutherland": (20.81, -32.38, 1760),
    "Cerro Tololo": (-70.8048, -30.1674, 2198),
}


def find_pairs():
    iers.conf.auto_download = False
    catalog = SkyCoord(357.8021716 * u.deg, -50.8698618 * u.deg, frame="icrs")
    with (ROOT / "forecast.csv").open() as src:
        rows = [
            r
            for r in csv.DictReader(src)
            if "2027-" in r["geocentric_utc"] and r["geocentric_utc"][:7] <= "2027-11"
        ]
    mid = Time([r["geocentric_utc"].replace(" UTC", "") for r in rows], scale="utc")
    duration = json.loads((ROOT / "result.json").read_text())["refit"]["duration_hours"]
    contacts = mid[:, None] + np.array([-1, 1])[None, :] * round(duration * 30) * u.min
    times = contacts[:, :, None] + np.arange(-150, 151, 5)[None, None, :] * u.min
    sun = get_sun(times)
    candidate = {}
    for name, (lon, lat, height) in SITES.items():
        where = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, height * u.m)
        frame = AltAz(obstime=times, location=where, pressure=0 * u.hPa)
        target = catalog.transform_to(frame)
        moon = get_body("moon", times, location=where)
        min_alt = target.alt.deg.min(axis=-1)
        max_sun = sun.transform_to(frame).alt.deg.max(axis=-1)
        min_dist = target.separation(moon.transform_to(frame)).deg.min(axis=-1)
        for i, j in zip(*np.where((min_alt >= 30) & (max_sun <= -18) & (min_dist >= 40))):
            candidate[i, j, name] = {
                "site": name,
                "start_utc": times[i, j, 0].isot[:16],
                "end_utc": times[i, j, -1].isot[:16],
                "min_altitude_deg": round(float(min_alt[i, j]), 1),
                "max_sun_deg": round(float(max_sun[i, j]), 1),
                "min_moon_distance_deg": round(float(min_dist[i, j]), 1),
            }
    rows_out = []
    for i, row in enumerate(rows):
        for a, b in product(SITES, repeat=2):
            if (i, 0, a) in candidate and (i, 1, b) in candidate:
                for j, site, edge in [(0, a, "ingress"), (1, b, "egress")]:
                    rows_out.append(
                        dict(cycle=row["cycle"], edge=edge, **candidate[i, j, site])
                    )
    if not rows_out:
        raise ValueError("No eligible contact pairs")
    write_table("visibility.csv", rows_out)
    return rows_out


if __name__ == "__main__":
    for row in find_pairs():
        print(row)
