"""Propagate a trusted staggered continuum interval to moving exposure edges."""
import argparse
from fractions import Fraction as Q
from math import ceil
import json
import sys

from .base_probe_continuum_clock import norm, sqrt_up
from .base_probe_exact_residual import lag
from .base_probe_staggered import ORIGINAL


def impulse(t, *, filtered=False, pulse=ORIGINAL):
    """Bound the time integral of the acceleration norm up to t in m/s."""
    knots = [Q(str(s)) for s in pulse.times]
    if not knots[0] <= t <= knots[-1]:
        raise ValueError("time outside the drive history")
    magnitudes = [norm([Q(str(x)) for x in pair]) for pair in pulse.drive]
    total = Q(0)
    state = (Q(0), Q(0))
    for a, b, x, y in zip(knots, knots[1:], magnitudes, magnitudes[1:]):
        if a < t:
            h = min(b, t)-a
            slope = (y-x)/(b-a)
            count = ceil(200*h) if filtered else 1
            step = h/count
            for i in range(count):
                v = x+i*step*slope
                if filtered:
                    state, _ = lag(step, state, total, v, slope)
                total += step*(v+slope*step/2)
    return state[1] if filtered else total


def move(interval, compliance, initial, start, end, edge, *, pulse=ORIGINAL):
    """Change each edge independently within the recorded history."""
    low, high = interval
    if low > high or compliance <= 0 or not 0 <= start < end <= Q(str(pulse.times[-1])):
        raise ValueError("invalid enclosure or time interval")
    width = end-start
    if not 0 <= 2*edge < width:
        raise ValueError("edge tolerance must preserve a positive duration")
    factor = sqrt_up(Q(12, 5)*compliance)
    opening = start+edge
    closing = min(end+edge, Q(str(pulse.times[-1])))
    # Energy passivity followed by a positive unit-gain lag. Bound the
    # removed/added areas before changing the averaging denominator.
    times = (opening, closing)
    raw = [max(abs(initial), factor*impulse(t, pulse=pulse)) for t in times]
    limits = [min(u, abs(initial)+factor*impulse(t, filtered=True, pulse=pulse))
              for t, u in zip(times, raw)]
    area = edge*sum(limits)
    short = width-2*edge
    long = closing-max(start-edge, Q(0))
    lower = (low*width-area)/(long if low*width >= area else short)
    upper = (high*width+area)/(long if high*width <= -area else short)
    sign = "positive" if lower > 0 else "negative" if upper < 0 else "unresolved"
    return dict(interval_m=list(map(str, interval)), unfiltered_limits_m=list(map(str, raw)),
                opening_limit_m=str(limits[0]),
                closing_limit_m=str(limits[1]), area_error_m_s=str(area),
                lower_m=str(lower), upper_m=str(upper), sign=sign,
                approximate_um=[float(x*10**6) for x in (lower, upper)])


def study(record, edge_us, *, pulse=ORIGINAL):
    if record["axes"] != ["y", "z"] or len(record["compliance_m_N"]) != 2:
        raise ValueError("need the two staggered patch components")
    rows = []
    for row, window in zip(record["rows"], pulse.windows, strict=True):
        a, b = (Q(str(x)) for x in window)
        if Q(row["end_s"]) != b:
            raise ValueError("wrong exposure end")
        item = dict(window_s=[str(a), str(b)])
        for j, axis in enumerate(record["axes"]):
            interval = [Q(row[k][j]) for k in ("best_lower_m", "best_upper_m")]
            item[axis] = move(interval, Q(record["compliance_m_N"][j]), Q(pulse.initial_nm[j], 10**9),
                              a, b, Q(edge_us)/10**6, pulse=pulse)
        rows.append(item)
    return dict(p=record["p"], steps_per_ms=record["steps_per_ms"],
                fan_order=record["fan_order"], count=record["count"], edge_us=str(edge_us),
                rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edge-us", type=Q, nargs="+", default=[Q(10), Q(50), Q(60)])
    args = parser.parse_args()
    data = json.load(sys.stdin)
    for edge in args.edge_us:
        print(json.dumps(study(data, edge), allow_nan=False))
