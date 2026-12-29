"""Separate placement of the resonance from truncation of the input band."""
import argparse
import json

import numpy as np
from os_physics import solve
if __package__:
    from .footprint_reference import fixed_case, hex_transfer, reduce
else:
    from footprint_reference import fixed_case, hex_transfer, reduce


def model(subdivisions):
    case = fixed_case(1, True, (800., 1800.), subdivisions)
    case["cross_spectrum"]["bands_Hz"] = [[800, 1200], [1000, 1600], [1400, 1650]]
    return case


def clipped(hz, psd, lo, hi):
    f = np.r_[lo, hz[(hz > lo) & (hz < hi)], hi]
    y = np.interp(f, hz, psd)
    return float(np.sqrt(np.diff(f) @ ((y[:-1]+y[1:])/2)))


def study(case):
    result = solve(case)
    hz = np.asarray(result["frequencies_Hz"])
    xyz = np.array(case["structure"]["nodes_m"])[case["observe"]]
    mode, u = hex_transfer(1, xyz, hz)
    q, _ = reduce(case, hz, u)
    p = result["exposures"][0]
    rows = []
    for band in result["bands"]:
        lo, hi = band["band_Hz"]
        a = band["linear_rms_rad"][0]
        b = clipped(hz, q["psd_rad2_Hz"], lo, hi)
        np.testing.assert_allclose(a, clipped(hz, p["linear_psd_rad2_Hz"], lo, hi))
        rows.append(dict(band_Hz=[lo, hi], tet_rad=a, hex_rad=b,
                         tet_fraction=(a/p["linear_rms_rad"])**2, hex_fraction=(b/q["rms_rad"])**2))
    return dict(step_Hz=float(hz[1]-hz[0]), hex_first_Hz=mode, tet_rad=p["linear_rms_rad"],
                hex_rad=q["rms_rad"], tet_peak_Hz=float(hz[np.argmax(p["linear_psd_rad2_Hz"])]),
                hex_peak_Hz=float(hz[np.argmax(q["psd_rad2_Hz"])]), bands=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--subdivisions", type=int, default=256)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    case = model(args.subdivisions)
    print(json.dumps(case if args.emit else study(case), allow_nan=False))
