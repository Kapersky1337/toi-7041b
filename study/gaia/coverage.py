"""Verify TOI-7041 b coverage and the extra TESScut hit on camera 2, CCD 2."""

import io
import json
import urllib.parse
import urllib.request
import zipfile

from astropy.io import fits
from astropy.wcs import WCS
from tess_stars2px import tess_stars2px_function_entry

RA, DEC = 357.8021716, -50.8698618
TIC = 201175570
TESSCUT = "https://mast.stsci.edu/tesscut/api/v0.1/"
QUERY = f"ra={RA}&dec={DEC}"


def fetch(url, payload=None):
    with urllib.request.urlopen(url, data=payload, timeout=180) as response:
        return response.read()


def check_cutout():
    # A TESScut match can fall on the collateral columns of a detector.
    url = TESSCUT + "astrocut?" + QUERY + "&x=9&y=9&units=px&sector=105"
    with zipfile.ZipFile(io.BytesIO(fetch(url))) as archive:
        (name,) = [s for s in archive.namelist() if s.endswith(".fits")]
        with fits.open(io.BytesIO(archive.read(name))) as h:
            assert [h[0].header[k] for k in ("SECTOR", "CAMERA", "CCD")] == [105, 2, 2]
            x, y = WCS(h[2].header).all_world2pix([[RA, DEC]], 0)[0]
            hdr = h[1].header
            assert hdr["TTYPE5"] == "FLUX"
            assert [hdr[k] for k in ("1CRP5P", "2CRP5P", "1CDL5P", "2CDL5P")] == [
                1,
                1,
                1,
                1,
            ]
            col, row = hdr["1CRV5P"], hdr["2CRV5P"]
            ny, nx = h[2].data.shape
            assert (nx, ny) == (9, 9) and col + nx - 1 < 45
            return {
                "url": url,
                "cadences": len(h[1].data),
                "columns": [col, col + nx - 1],
                "rows": [row, row + ny - 1],
                "projected_column": round(float(x + col), 4),
                "projected_row": round(float(y + row), 4),
                "science_columns": [45, 2092],
                "science_pixels_in_cutout": 0,
            }


def main():
    req = {
        "service": "Mast.Caom.Filtered",
        "params": {
            "columns": "obsid,obs_id,target_name,provenance_name,sequence_number,dataURL",
            "filters": [
                {"paramName": "target_name", "values": [str(TIC)]},
                {"paramName": "obs_collection", "values": ["HLSP", "TESS"]},
            ],
        },
        "format": "json",
        "pagesize": 300,
    }
    api = "https://mast.stsci.edu/api/v0/invoke"
    data = json.loads(
        fetch(api, urllib.parse.urlencode({"request": json.dumps(req)}).encode())
    )
    assert data["status"] == "COMPLETE" and len(data["data"]) < req["pagesize"]
    sectors = sorted({int(v["sequence_number"]) for v in data["data"]})
    cut = json.loads(fetch(TESSCUT + "sector?" + QUERY))
    cut_sectors = sorted({int(v["sector"]) for v in cut["results"]})
    result = tess_stars2px_function_entry(TIC, RA, DEC)
    on_chip = sorted({int(k) for k in result[3]})
    nominal = [int(s) for s in result[-1].sectors]
    assert all(i in nominal for i in range(1, 135))
    out = {
        "target_tic": TIC,
        "mast_rows": len(data["data"]),
        "mast_sectors": sectors,
        "tesscut_sectors": cut_sectors,
        "tess_point_1_to_134": [i for i in on_chip if i <= 134],
        "sector_105": check_cutout(),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
