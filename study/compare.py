"""Compute four constant-period forecasts in approximate geocentric UTC."""

import csv

from report import SPOC, utc, write_table
from timing import EXOFOP, JD, PAPER, ROOT, clock


def compare():
    output = []
    with (ROOT / "forecast.csv").open() as f:
        for row in csv.DictReader(f):
            cycle = int(row["cycle"])
            observed = float(row["bjd_tdb"])
            assert utc(observed) == row["geocentric_utc"]
            dates = {
                key: utc(JD + clock(model, cycle))
                for key, model in (("paper_utc", PAPER), ("exofop_utc", EXOFOP), ("spoc96_utc", SPOC))
            }
            output.append({**row, **dates})
    assert len(output) == 39
    assert output[0]["exofop_utc"] == "2026-12-27 09:30 UTC"
    assert output[0]["spoc96_utc"] == "2026-12-27 03:20 UTC"
    write_table("comparison.csv", output)


if __name__ == "__main__":
    compare()
