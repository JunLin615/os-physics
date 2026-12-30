"""Cancel affine common motion across unequal detector exposures."""
from fractions import Fraction
import math


def _number(x, signed=False):
    if type(x) not in (float, int) or not math.isfinite(x) or (not signed and x < 0):
        raise ValueError("finite values required, only readings may be negative")
    return Fraction(x)


def _gate(row):
    if not isinstance(row, list) or not row:
        raise ValueError("supply a nonempty list of [start_s, end_s, mass]")
    pieces = []
    for part in row:
        if not isinstance(part, list) or len(part) != 3:
            raise ValueError("expected [start_s, end_s, mass]")
        a, b, w = map(_number, part)
        if a > b or not w:
            raise ValueError("ordered shutter endpoints and positive mass required")
        pieces.append((a, b, w))
    total = sum(w for a, b, w in pieces)
    return [(a, b, w/total) for a, b, w in pieces]


def _hinge(a, b, t):
    # Mean of (time-t)+ on a uniform exposure or a point.
    if t >= b:
        return 0
    if t <= a:
        return (a+b)/2-t
    return (b-t)**2/(2*(b-a))


def _area(x, y, z, width, depth):
    """Enclose the integral of |quadratic| from its Bernstein controls."""
    signed = width*(x+y+z)/3
    if min(x, y, z) >= 0 or max(x, y, z) <= 0:
        return abs(signed), abs(signed)
    if not depth:
        return abs(signed), width*(abs(x)+abs(y)+abs(z))/3
    p, q = (x+y)/2, (y+z)/2
    m = (p+q)/2
    left = _area(x, p, m, width/2, depth-1)
    right = _area(m, q, z, width/2, depth-1)
    return left[0]+right[0], left[1]+right[1]


def _kernel(pieces, depth):
    def value(t):
        return sum(w*_hinge(a, b, t) for a, b, w in pieces)

    cuts = sorted({x for a, b, w in pieces for x in (a, b)})
    lo = hi = 0
    x = value(cuts[0])
    for a, b in zip(cuts, cuts[1:]):
        z = value(b)
        y = 2*value((a+b)/2)-(x+z)/2
        lower, upper = _area(x, y, z, b-a, depth)
        lo += lower
        hi += upper
        x = z
    return lo, hi


def _round(x, direction=1):
    f = float(x)
    if (Fraction(f)-x)*direction < 0:
        return math.nextafter(f, direction*math.inf)
    return f


def solve(baseline_m, shutters, readings_m, acceleration_m_s2, speed_m_s,
          jitter_s, local_error_m, differential_bias_m, depth=12, speed_panels=None, fit_motion=False):
    """Near, far, near readings in +y. Infer (near minus far)/baseline."""
    length = _number(baseline_m)
    if not length or type(depth) is not int or not 0 <= depth <= 48:
        raise ValueError("positive baseline and integer depth from 0 through 48 required")
    for v in (shutters, readings_m, jitter_s, local_error_m):
        if not isinstance(v, list) or len(v) != 3:
            raise ValueError("supply near, far, near triples")
    gates = list(map(_gate, shutters))
    t0, t1, t2 = times = [sum(w*(a+b)/2 for a, b, w in gate) for gate in gates]
    if not t0 < t1 < t2:
        raise ValueError("near exposure centroids must strictly bracket far")
    weights = [(t2-t1)/(t2-t0), Fraction(-1), (t1-t0)/(t2-t0)]
    pieces = [(a, b, c*w) for c, gate in zip(weights, gates) for a, b, w in gate]
    lo, hi = _kernel(pieces, depth)
    shifts = list(map(_number, jitter_s))
    if any(a < j for gate, j in zip(gates, shifts) for a, b, w in gate):
        raise ValueError("jitter permits exposure before time zero")
    latest = max(b+j for gate, j in zip(gates, shifts) for a, b, w in gate)
    reading = sum(c*_number(v, True) for c, v in zip(weights, readings_m))
    bounds = dict(
        curvature=_number(acceleration_m_s2)*hi,
        timing=_number(speed_m_s)*sum(abs(c)*j for c, j in zip(weights, shifts)),
        local=sum(abs(c)*_number(e) for c, e in zip(weights, local_error_m)),
        bias=_number(differential_bias_m),
    )
    radius = sum(bounds.values())
    extra = {}
    if speed_panels is not None:
        from ._monitor_speed import tighten
        extra, radius = tighten(pieces, speed_panels, _number(speed_m_s),
                                _number(acceleration_m_s2), depth, bounds, length, radius)
    if type(fit_motion) is not bool:
        raise ValueError("fit_motion requires a boolean")
    if fit_motion:
        from ._monitor_fit import fit
        extra["motion_fit"] = fit(gates, readings_m, local_error_m, shifts, length,
                                  _number(speed_m_s), _number(acceleration_m_s2),
                                  _number(differential_bias_m), latest)
        if speed_panels is not None:
            from ._monitor_fit import condition
            extra["conditioned"] = condition(
                gates, readings_m, local_error_m, shifts, length, _number(speed_m_s),
                _number(acceleration_m_s2), _number(differential_bias_m), speed_panels,
                depth, reading, radius)
    return dict(**extra, centroids_s=list(map(float, times)), weights=list(map(float, weights)),
                kernel_area_s2=[_round(lo, -1), _round(hi)],
                latest_available_s=_round(latest), indicated_rad=float(reading/length),
                bounds_rad={k: _round(v/length) for k, v in bounds.items()},
                radius_rad=_round(radius/length),
                interval_rad=[_round((reading-radius)/length, -1),
                              _round((reading+radius)/length)])
