"""Smallest common clock-scale error consistent with the eighth synthetic target."""
import argparse
import json

import numpy as np

from .base_probe_wave_drag import EDGES, LIMIT, POINT
from .base_probe_wave_locus import minimum
from .base_probe_wave_offset import regions, replay, traces


def search(points, pair, allowance, cap, a, b, resolution, limit):
    """Nonnegative clock cost [a,b], linear interpolant between two spatial fields."""
    joint = np.concatenate(pair)
    # Distance to the axis-aligned hull at each gate can reject cheaply.
    gap = np.maximum(0., np.maximum(joint.min(axis=0), -joint.max(axis=0)))
    if np.linalg.norm(gap, axis=1).max() > cap+allowance:
        return np.inf, np.inf, None
    floor, _, _, _ = minimum(joint, 1.e-6, limit)
    if floor > cap+allowance:
        return np.inf, np.inf, None
    if b-a <= resolution:
        for value, cost in zip(pair, [a, b], strict=True):
            _, peak, weights, _ = minimum(value, 1.e-6, limit)
            if peak+allowance <= cap:
                return a, cost, dict(witness_yz_m=(weights @ points).tolist(),
                                     witness_peak_upper_nm=float(peak+allowance))
        return a, np.inf, None
    half = (a+b)/2
    middle = (pair[0]+pair[1])/2
    lo, hi, result = search(points, (pair[0], middle), allowance, cap, a, half, resolution, limit)
    if result:
        return lo, hi, result
    low, high, witness = search(points, (middle, pair[1]), allowance, cap, half, b, resolution, limit)
    return min(lo, low), high, witness


def study(n=24, k=2, delay_us=20., cells=16, y_mm=24., z_mm=4., resolution_us=.01, limit=40, focus_us=()):
    if (not 0 < delay_us <= 250 or not 0 < resolution_us < np.inf
            or type(cells) is not int or cells < 1 or type(limit) is not int or limit < 1):
        raise ValueError("require positive counts, delay up to 250 us and positive resolution")
    if not all(0 < z < delay_us for z in focus_us):
        raise ValueError("extra clock knots must lie inside the positive cost range")
    side = np.union1d(np.linspace(0., delay_us, cells+1), focus_us)
    cells = len(side)-1
    offsets = np.r_[-side[:0:-1], side]
    values, margins, tail = traces(n, k, offsets*1.e-6, True)
    pieces = list(regions(n, k, y_mm, z_mm, values))
    if not pieces:
        raise ArithmeticError("no tip coverage")
    best, lower, witness = np.inf, np.inf, {}
    for i in range(cells):
        a, b = offsets[cells+i:cells+i+2]
        if a >= best:
            break
        for sign in (-1, 1):
            j = cells+i*sign
            allowance = margins[min(j, j+sign)]+tail
            for points, field in pieces:
                low, high, result = search(points, field[[j, j+sign]], allowance,
                                           LIMIT*1.e9, a, b, max(resolution_us, (b-a)/256), limit)
                lower = min(low, lower)
                if high < best:
                    best = high
                    witness = dict(result, witness_delay_us=float(sign*best),
                                   shift_mm=float(np.linalg.norm(result["witness_yz_m"]-
                                                                 np.array(POINT[1:]))*1.e3))
    if not np.isfinite(lower):
        witness["status"] = "excluded"
    else:
        witness["minimum_us"] = [float(lower), float(best) if witness else None]
        witness["minimum_ppm"] = [x/float(EDGES[-1]) if x is not None else None
                                   for x in witness["minimum_us"]]
        witness["status"] = "resolved" if best-lower <= resolution_us else "unresolved"
    return dict(cells=[n, k, k], delay_us=delay_us, stretch=True, intervals=2*cells,
                half_width_mm=[y_mm, z_mm], resolution_us=resolution_us,
                chord_max_nm=float(max(margins)), modal_and_time_nm=float(tail), **witness)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=24)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--delay-us", type=float, default=20.)
    parser.add_argument("--cells", type=int, default=16)
    parser.add_argument("--y-mm", type=float, default=24.)
    parser.add_argument("--z-mm", type=float, default=4.)
    parser.add_argument("--focus-us", type=float, nargs="+", default=())
    parser.add_argument("--resolution-us", type=float, default=.01)
    parser.add_argument("--limit", type=int, default=40)
    parser.add_argument("--emit", action="store_true")
    options = vars(parser.parse_args())
    emit = options.pop("emit")
    result = study(**options)
    print(json.dumps(replay(result) if emit and "witness_yz_m" in result else result, allow_nan=False))
