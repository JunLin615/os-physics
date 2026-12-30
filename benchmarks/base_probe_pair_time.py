"""Propagate the fourth-pulse first pair with Gram correction and split the remaining modes."""
import argparse
from fractions import Fraction as Q
import json
from math import factorial

import numpy as np

from .base_probe_gap import bounds, dot, multiply, root_upper, upward
from .base_probe_reversal import COUNT, LIMIT, patch_system
from .base_probe_staggered import CROSS, TAU
from .base_sync import _propagate


def weight(square, drive, window):
    """Rational center and error for one filtered displacement mean, unit input axis."""
    a, b = map(Q, window)
    times = list(map(Q, CROSS.times.tolist()))
    force = list(map(Q, (-drive).tolist()))
    if not (0 < square <= 6000 and 0 < a < b <= times[-1] and max(map(abs, force)) <= 1):
        raise ValueError("positive low mode, bounded pulse and interior gate required")
    state = [Q()]*4
    error = Q()
    scale = 2**180
    lag = 1/Q(TAU)
    knots = sorted(set(times+[a, b]))
    for left, right in zip(knots, knots[1:]):
        if left >= b:
            break
        i = times.index(max(t for t in times if t <= left))
        slope = (force[i+1]-force[i])/(times[i+1]-times[i])
        f = force[i]+slope*(left-times[i])
        dt = right-left
        # [q, q'/100, sensor, 100*area, f/10000, f'/1e6]
        if dt*max(2*lag, 100+square/100+20+square/10000) > 4:
            raise ValueError("subdivide long interval")
        term = state+[f/10000, slope/1000000]
        total = term.copy()
        initial = max(map(abs, term))
        for k in range(1, 61):
            x, v, y, _, g, h = term
            rhs = [100*v, -square*x/100-(20+square/10000)*v+100*g,
                   lag*(x-y), 100*y, 100*h, Q()]
            term = [Q(int(z*dt*scale/k), scale) for z in rhs]
            total = [x+y for x, y in zip(total, term, strict=True)]
        state = total[:4]
        # Each term rounding propagates by at most exp(4) < 55.
        error = 55*(error+Q(60, scale)+initial*Q(4**61, factorial(61)))
        if right == a:
            state[3] = Q()
    return state[3]/(100*(b-a)), error/(100*(b-a))


def weights(mode, window):
    lo, hi = map(Q, mode["eigenvalue_interval_per_s2"])
    q = (lo+hi)/2
    t = Q(window[1])
    # An impulse response has |h| <= t and |h'| <= 1 by passive energy decay.
    drift = (hi-lo)/2*(t*t/2)*(t*t/2+t/10000)
    return [(val, err+drift) for val, err in (weight(q, drive, window) for drive in CROSS.drive.T)]


def coefficients(system, pair):
    x, y = [list(map(Q, row.tolist())) for row in pair.T]
    mx, my = [multiply(system["mass"], col) for col in pair.T]
    a, b, c = dot(x, mx), dot(y, my), dot(x, my)

    def evaluate(read, load):
        l, f = [list(map(Q, v.tolist())) for v in (read, load)]
        lx, ly, fx, fy = dot(l, x), dot(l, y), dot(f, x), dot(f, y)
        return ((b*lx*fx+a*ly*fy-c*(lx*fy+ly*fx))/(a*b-c*c), ly*fy/b)

    return [[evaluate(l, f) for f in system["loads"]] for l in system["read"]]


def enclose(report, coeff, window):
    one, two = [weights(m, window) for m in report["modes"]]
    rows = []
    for i, row in enumerate(coeff):
        center = common = split = time = Q()
        for j, (both, second) in enumerate(row):
            w, e = one[j]
            v, d = two[j]
            center += both*w+second*(v-w)
            common += (abs(w)+e)*Q(report["pair"]["read_load_abs_error"][i][j])
            split += (abs(v-w)+e+d)*Q(report["modes"][1]["read_load_abs_error"][i][j])
            time += abs(both-second)*e+abs(second)*d
        midpoint = float(center)
        time += abs(Q(midpoint)-center)
        rows.append(dict(center_m=midpoint, common_m=upward(common), split_m=upward(split),
                         time_m=upward(time), radius_m=upward(common+split+time)))
    return rows


def remainder(system, square, basis, windows):
    read = system["read"] @ basis
    force = -CROSS.drive @ (system["loads"] @ basis)
    areas = np.array([_propagate(square, r, force, CROSS.times, windows.ravel(),
                                 20+.0001*square, TAU, False, integrate=True) for r in read])
    return (np.diff(areas.reshape(2, -1, 2), axis=2)[:, :, 0]/np.diff(windows)[:, 0]).T


def study(data, low=5, high=7, count=COUNT):
    windows = CROSS.windows[-1]-np.array([0., 398.3])[:, None]/1000*1e-6
    parts = []
    for p, cut in ((low, count), (high, None)):
        system = patch_system(p)
        basis = data[f"vectors_{p}"][:, :cut]
        pair = basis[:, :2]
        check = bounds(system, pair, (p+1)**2, floor=20000)
        coeff = coefficients(system, pair)
        rest = remainder(system, data[f"square_{p}"][2:cut], basis[:, 2:], windows)
        parts.append([(enclose(check, coeff, w), r) for w, r in zip(windows, rest, strict=True)])
    results = []
    for (a, x), (b, y) in zip(*parts, strict=True):
        delta = [Q(i["center_m"])-Q(j["center_m"])+Q(u)-Q(v)
                 for i, j, u, v in zip(a, b, x.tolist(), y.tolist(), strict=True)]
        radius = [Q(i["radius_m"])+Q(j["radius_m"]) for i, j in zip(a, b, strict=True)]
        norm = root_upper(dot(delta, delta))
        allowance = root_upper(dot(radius, radius))
        margin = norm-Q(1, 2**130)-allowance-Q(LIMIT)
        results.append(dict(edges_s=windows[len(results)].tolist(), low=a, high=b,
                            other_low_m=x.tolist(), other_high_m=y.tolist(),
                            combined_norm_m=float(norm), pair_only_allowance_m=upward(allowance),
                            conditional_margin_lower_m=-upward(-margin)))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    args = parser.parse_args()
    with np.load(args.archive, allow_pickle=False) as archive:
        print(json.dumps(study(archive), allow_nan=False))
