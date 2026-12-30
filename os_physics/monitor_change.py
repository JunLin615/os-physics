"""Change of two bracketed detector angles on a common motion history."""
from fractions import Fraction

from .monitor_bracket import _gate, _kernel, _number, _round


def _distance(pieces):
    """Integral of absolute cumulative signed mass for a zero-total group."""
    knots = sorted({x for a, b, w in pieces for x in (a, b)})
    total = Fraction(0)
    for left, right in zip(knots, knots[1:]):
        def mass(t):
            # On this open span include jumps at left, exclude at right.
            return sum((w if b <= left else 0 if a >= right else w*(t-a)/(b-a))
                       for a, b, w in pieces)
        x, y = mass(left), mass(right)
        area = (abs(x)+abs(y))/2
        if x*y < 0:
            area = (x*x+y*y)/(2*(abs(x)+abs(y)))
        total += (right-left)*area
    return total


def _relative(groups, jitter, panels, depth):
    """Supremum of signed hinge area over continuous relative offset."""
    if len(groups) != 2 or any(sum(w for a, b, w in g) for g in groups.values()):
        raise ValueError("relative search requires two zero-total clock groups")
    # Translate the whole kernel to fix one group. For the other, the
    # derivative of the hinge sum is minus the signed cumulative mass
    # a.e., so its L1 norm controls translations even across point gates.
    moving, fixed = sorted(groups.values(), key=_distance)
    rate = _distance(moving)
    span = sum(map(_number, jitter.values()))
    radius = span/panels
    lo, hi = 0, 0
    for i in range(panels):
        delta = (2*i+1)*radius-span
        pieces = fixed+[(a+delta, b+delta, w) for a, b, w in moving]
        low, high = _kernel(pieces, depth)
        lo = max(lo, low)
        hi = max(hi, high+radius*rate)
    return lo, hi


def solve(*, baseline_m, shutters, readings_m, local_error_m, acceleration_m_s2,
          speed_m_s, bias_change_m, clock_ids, clock_jitter_s, depth=12, relative_panels=None,
          speed_panels=None):
    """Second minus first near/far/near estimate, both in the same frame."""
    length = _number(baseline_m)
    acc, speed = map(_number, (acceleration_m_s2, speed_m_s))
    if not length or type(depth) is not int or not 0 <= depth <= 48:
        raise ValueError("positive baseline and integer depth in [0,48] required")
    for seq in (shutters, readings_m, local_error_m, clock_ids):
        if not isinstance(seq, list) or len(seq) != 6:
            raise ValueError("supply two consecutive near/far/near triples")
    if (not isinstance(clock_jitter_s, dict) or
            any(not isinstance(k, str) or not k.strip() for k in clock_ids)
            or set(clock_ids) != set(clock_jitter_s)):
        raise ValueError("supply one jitter bound per named clock")
    gates = list(map(_gate, shutters))
    weights = []
    for i, sign in ((0, -1), (3, 1)):
        x, y, z = [sum(w*(a+b)/2 for a, b, w in gate) for gate in gates[i:i+3]]
        if not x < y < z:
            raise ValueError("each far centroid must be strictly bracketed")
        weights.extend([sign*(z-y)/(z-x), Fraction(-sign), sign*(y-x)/(z-x)])
    groups = {k: [] for k in clock_jitter_s}
    for c, key, gate in zip(weights, clock_ids, gates):
        groups[key].extend((a, b, c*w) for a, b, w in gate)
    timing = independent = latest = Fraction(0)
    for key, pieces in groups.items():
        shift = _number(clock_jitter_s[key])
        if min(a for a, b, w in pieces) < shift:
            raise ValueError("clock may sample before time zero")
        latest = max(latest, max(b for a, b, w in pieces)+shift)
        separate = shift*speed*sum(abs(w) for a, b, w in pieces)
        independent += separate
        if sum(w for a, b, w in pieces) == 0:
            separate = min(separate, shift*acc*_distance(pieces))
        timing += separate
    # Translating every shutter together simply translates the signed kernel.
    if len(groups) == 1:
        timing = Fraction(0)
    lo, hi = _kernel([p for group in groups.values() for p in group], depth)
    reading = sum(c*_number(x, True) for c, x in zip(weights, readings_m))
    bounds = dict(curvature=acc*hi, timing=timing, bias_change=_number(bias_change_m),
                  local=sum(abs(c)*_number(e) for c, e in zip(weights, local_error_m)))
    radius = sum(bounds.values())
    extra = {}
    if speed_panels is not None:
        from ._monitor_speed import tighten
        extra, radius = tighten([p for g in groups.values() for p in g], speed_panels,
                                speed, acc, depth, bounds, length, radius)
    if relative_panels is not None:
        if type(relative_panels) is not int or relative_panels < 1:
            raise ValueError("positive integer relative_panels required")
        a, b = _relative(groups, clock_jitter_s, relative_panels, depth)
        motion = min(radius-bounds["bias_change"]-bounds["local"], acc*b)
        radius = motion+bounds["bias_change"]+bounds["local"]
        extra.update(relative_area_sup_s2=[_round(a, -1), _round(b)],
                     motion_bound_rad=_round(motion/length))
    return dict(**extra, weights=list(map(float, weights)), indicated_change_rad=float(reading/length),
                kernel_area_s2=[_round(lo, -1), _round(hi)], latest_available_s=_round(latest),
                separate_timing_rad=_round(independent/length),
                bounds_rad={k: _round(v/length) for k, v in bounds.items()},
                interval_rad=[_round((reading-radius)/length, -1),
                              _round((reading+radius)/length)])
