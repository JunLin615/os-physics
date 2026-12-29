"""Audit frequency interpolation of the complex root-to-probe response."""
import argparse
import json

import numpy as np
from os_physics import solve
if __package__:
    from .drive_space import case, LAG, OFFSET
else:
    from drive_space import case, LAG, OFFSET


def interpolate(grid, z, hz):
    """Remove known common delay before linear interpolation, then restore it."""
    i = int(np.searchsorted(grid, hz))
    if not 0 < i < len(grid) or grid[i] == hz:
        raise ValueError("holdout must be strictly inside a sampling interval")
    lo, hi = grid[i-1:i+1]
    a = (hz-lo)/(hi-lo)
    return ((1-a)*z[i-1]*np.exp(2j*np.pi*LAG*(lo-hz))
            + a*z[i]*np.exp(2j*np.pi*LAG*(hi-hz))), [lo, hi]


def probes(row):
    return (np.asarray(row["displacement_real_m"])[:, 2]
            + 1j*np.asarray(row["displacement_imag_m"])[:, 2])


def angles(hz, z, windows):
    # Independent endpoint integral, with lag already in the phasors.
    iw = 2j*np.pi*hz
    t = np.asarray(windows).reshape(-1, 2, 2) + np.array([[0.], [OFFSET]])
    start, stop = t[:, :, 0], t[:, :, 1]
    mean = z*(np.exp(iw*stop)-np.exp(iw*start))/(iw*(stop-start))
    return np.arctan2((mean[:, 0]-mean[:, 1]).real, .09)


def study(n, hex_n, grid, held, spring=9e7):
    if __package__:
        from .shutter_reference import responses
    else:
        from shutter_reference import responses
    if (min(n, hex_n) < 1 or len(grid) < 2 or not held
            or not np.all(np.diff(grid) > 0) or not np.all(np.diff(held) > 0)
            or not np.all(np.isfinite([*grid, *held, spring]))
            or min(grid[0], held[0], spring) <= 0):
        raise ValueError("use positive mesh sizes, stiffness and increasing positive frequencies")
    train = case(n, grid, spring)
    train.pop("audit_modes")
    knots = np.array([probes(row) for row in solve(train)["samples"]])
    predictions = [interpolate(grid, knots, f) for f in held]
    check = case(n, held, spring)
    direct = solve(check)["samples"]
    reference = responses(hex_n, held, spring, modes=4)
    for hz, (pred, bounds), row, (spectrum, q2) in zip(
            held, predictions, direct, reference, strict=True):
        tet = probes(row)
        ref = q2*np.exp(-2j*np.pi*hz*LAG)
        windows = check["exposure"]["windows_s"] + [[0., .25/hz]*2]
        p, d, r = (angles(hz, z, windows) for z in (pred, tet, ref))
        np.testing.assert_allclose(d[:2], [w["reading_rad"] for w in row["exposures"]],
                                   atol=1e-15, rtol=1e-10)
        audit = row["audit"]
        yield dict(tet_n=n, hex_n=hex_n, spring_N_m=spring, held_Hz=hz,
                   bracket_Hz=bounds, tet_modes_Hz=audit["natural_Hz"],
                   hex_modes_Hz=spectrum.tolist(), windows_s=windows, far_offset_s=OFFSET,
                   interpolation_m=abs(pred-tet).tolist(), spatial_m=abs(tet-ref).tolist(),
                   predicted_rad=p.tolist(), hex_rad=r.tolist(),
                   interpolation_rad=(p-d).tolist(), spatial_rad=(d-r).tolist(),
                   total_rad=(p-r).tolist(), modal_minus_direct_rad=audit["modal_minus_direct_rad"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--hex", type=int, default=2)
    parser.add_argument("--spring", type=float, default=9e7)
    parser.add_argument("--grid", type=float, nargs="+", default=[250, 750, 1000, 1600, 3000, 5000, 6000])
    parser.add_argument("--held", type=float, nargs="+",
                        default=[500, 1090, 1200, 1528, 4000, 5280])
    args = parser.parse_args()
    try:
        for result in study(args.n, args.hex, args.grid, args.held, args.spring):
            print(json.dumps(result, allow_nan=False))
    except ValueError as exc:
        parser.error(str(exc))
