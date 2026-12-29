"""Shift the common temperature datum under linear temperature-dependent expansion."""
import json

from .fixture_threshold import Fixture, crossing


def shift(plane=1, layers=2, slope=2e-8, offset=1.):
    f = Fixture(plane, layers, 12, alpha_slope_per_K2=slope)
    rows = []
    for d in (0., offset):
        r = crossing(f, 20., (300.09+d,300.11+d), bath_K=299.02+d)
        rows.append(r)
    report = dict(plane=plane, layers=layers, alpha_slope_per_K2=slope, shift_K=offset,
                  crossings=rows)
    if all("crossing_K" in r for r in rows):
        report["excess_shift_K"] = rows[1]["crossing_K"]-rows[0]["crossing_K"]-offset
    return report


if __name__ == "__main__":
    for p, z in ((1,2), (1,4), (2,4)):
        for slope in (0., 2e-8):
            print(json.dumps(shift(p,z,slope), allow_nan=False), flush=True)
