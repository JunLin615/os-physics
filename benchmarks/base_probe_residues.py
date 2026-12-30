"""Check clock witnesses with independent ramp-response residues for simple poles."""
import argparse
import json

import numpy as np

from .base_probe_ritz import problem
from .base_probe_ritz_clock import study


def ramp(t, square, decay, tau):
    """Time integral of filtered displacement for a unit force ramp from rest."""
    t = np.asarray(t)[:, None]
    square, decay = map(np.asarray, (square, decay))
    if not tau > 0 or np.any(square <= 0) or np.any(decay < 0) or np.any(t < 0):
        raise ValueError("require positive lag and stiffness, nonnegative damping and time")
    # Invert 1/[s^3 (1+tau*s) (s^2+decay*s+square)]. The constant
    # at the triple zero pole cancels the simple residues at t=0.
    fast = -.5*(decay+np.emath.sqrt(decay**2-4*square))
    slow = square/fast
    lag = -1./tau
    for a, b in ((fast, slow), (fast, lag), (slow, lag)):
        if np.any(abs(a-b) <= np.sqrt(np.finfo(float).eps)*np.maximum(abs(a), abs(b))):
            raise ArithmeticError("coincident or nearly coincident poles")
    value = (t*t/2-t*(tau+decay/square))/square
    for a, b, c in ((fast, slow, lag), (slow, fast, lag), (lag, fast, slow)):
        value += (np.expm1(a*t)/(tau*a**3*(a-b)*(a-c))).real
    return value


def readings(p, offsets, slopes):
    meta, square, projection, force, times, decay, tau = problem(p, (.07, .09, .05, .07), slopes)
    if np.any(force[0]):
        raise ValueError("ramp superposition requires zero initial force")
    windows = np.array(meta["windows_s"])[None]+np.asarray(offsets)[:, None, None]
    if windows.min() < times[0] or windows.max() > times[-1]:
        raise ValueError("delay exceeds record")
    slope = np.diff(force, axis=0)/np.diff(times)[:, None]
    change = np.diff(slope, axis=0, prepend=np.zeros_like(slope[:1]))
    area = np.zeros(windows.size)
    for start, jump in zip(times[:-1], change, strict=True):
        response = ramp(np.maximum(0., windows.ravel()-start), square, decay, tau)
        area += response @ (projection*jump)
    return (np.diff(area.reshape(windows.shape))/np.diff(windows))[:, :, 0]


def check(p, per_ms=100, slopes=(0., 0.)):
    row = study(p, counts=(), per_ms=per_ms, slopes=slopes)
    series = row["windows"]+[row["second_minus_first"]]
    offsets = [entry["full"][side+"_offset_s"] for entry in series for side in ("min", "max")]
    means = readings(p, offsets, slopes)
    values = np.column_stack([means, means[:, 1]-means[:, 0]])
    for i, entry in enumerate(series):
        for j, side in enumerate(("min", "max")):
            full = entry["full"]
            full[side+"_residue_minus_step_m"] = float(values[2*i+j, i]-full[side+"_m"])
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degrees", nargs="+", type=int, default=[2, 3, 4, 5])
    parser.add_argument("--slopes", nargs=2, type=float, default=[0., 0.])
    parser.add_argument("--per-ms", type=int, default=100)
    args = vars(parser.parse_args())
    for p in args.pop("degrees"):
        try:
            result = check(p, **args)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            result = dict(p=p, unresolved=str(exc))
        print(json.dumps(result, allow_nan=False))
