"""Can the same translation fit both near readings?"""
from fractions import Fraction as Q
from itertools import combinations

from .monitor_bracket import _number, _round
from .monitor_change import _distance


def fit(gates, readings, errors, shifts, length, speed, acceleration, bias, latest):
    values = [_number(x, True) for x in readings]
    e = list(map(_number, errors))
    y0, y1, y2 = values
    # For a Lipschitz trajectory the integral against the difference
    # of near shutters is bounded by speed times the 1-Wasserstein distance.
    signed = gates[2]+[(a, b, -w) for a, b, w in gates[0]]
    span = _distance(signed)+shifts[0]+shifts[2]
    required = max(Q(0), abs(y2-y0)-e[2]-e[0])/span
    result = dict(necessary_speed_m_s=_round(required, -1), witnesses=[])
    if required > speed:
        return dict(result, status="incompatible_near_readings")

    # Nominal shifts are admissible. Restrict to z(t) = v t + a t²/2,
    # whose derivative extrema are at the two ends of the full time range.
    moments = [(sum(w*(l+r)/2 for l, r, w in gate),
                sum(w*(l*l+l*r+r*r)/6 for l, r, w in gate)) for gate in gates]
    d = moments[2][0]-moments[0][0]
    f = moments[2][1]-moments[0][1]
    lines = [(1, 0, speed), (1, 0, -speed), (1, latest, speed), (1, latest, -speed),
             (0, 1, acceleration), (0, 1, -acceleration)]
    # Intersect near-offset intervals. Include both feasibility boundaries
    # and both switches of their active endpoint in the line arrangement.
    lines += [(d, f, y2-y0+i*e[0]+j*e[2]) for i in (-1, 1) for j in (-1, 1)]
    candidates = []
    for (p, q, r), (s, t, u) in combinations(lines, 2):
        det = p*t-q*s
        if not det:
            continue
        v, a = (r*t-q*u)/det, (p*u-r*s)/det
        if abs(a) > acceleration or max(abs(v), abs(v+a*latest)) > speed:
            continue
        m = [y-v*x-a*z for y, (x, z) in zip(values, moments)]
        low, high = max(m[0]-e[0], m[2]-e[2]), min(m[0]+e[0], m[2]+e[2])
        if low > high:
            continue
        for sign, near in ((-1, low), (1, high)):
            far = m[1]-sign*e[1]
            offset = -sign*bias
            angle = (near-far-offset)/length
            candidates.append((angle, v, a, near, far, offset, [m[0]-near, m[1]-far, m[2]-near]))
    if not candidates:
        return dict(result, status="unresolved")
    for angle, v, a, near, far, offset, local in (min(candidates), max(candidates)):
        result["witnesses"].append(dict(
            angle_rad=[_round(angle, -1), _round(angle)], initial_speed_m_s=float(v),
            acceleration_m_s2=float(a), near_m=float(near-offset), far_m=float(far),
            near_bias_m=float(offset), local_m=list(map(float, local))))
    return dict(result, status="both_signs" if min(candidates)[0] < 0 < max(candidates)[0]
                else "witnessed")
