"""Check one offline stress relaxation rate against several reentry observations."""
import math

from mpmath.ctx_iv import MPIntervalContext


def _number(x):
    if (type(x) not in (float, int) or not 0 <= x < math.inf or x != float(x)):
        raise ValueError("expected nonnegative finite binary64 quantity")
    return x


def _event(row):
    names = ("gap_s", "exit_norm_Pa", "entry_cap_Pa", "area_m2", "stiffness_Pa_m")
    if not isinstance(row, dict) or set(row) != {*names, "entry_norm_Pa"}:
        raise ValueError("expected gap, exit norm, entry cap, area, stiffness and entry interval")
    t, e, c, area, k = (_number(row[key]) for key in names)
    window = row["entry_norm_Pa"]
    if not (t and area and k and isinstance(window, list) and len(window) == 2
            and _number(window[0]) <= _number(window[1])):
        raise ValueError("positive duration, area, stiffness and ordered entry interval required")
    return t, e, c, area, k, *window


def _out(x):
    lo, hi = float(x.a), float(x.b)
    if not math.isfinite(hi):
        raise ArithmeticError("result exceeds binary64 range")
    if lo > x.a:
        lo = math.nextafter(lo, -math.inf)
    if hi < x.b:
        hi = math.nextafter(hi, math.inf)
    if not math.isfinite(hi):
        raise ArithmeticError("result exceeds binary64 range")
    return [lo, hi]


def _budget(iv, events, rate):
    off = projection = retained = iv.mpf(0)
    norms = []
    for t, e, c, area, k, _, _ in events:
        scale = iv.mpf(area)/k/2
        x = iv.mpf(0) if rate is None else iv.mpf(e)*iv.exp(-iv.mpf(rate)*t)
        y = iv.mpf([min(c, x.a), min(c, x.b)])
        norms.append(_out(y))
        off += scale*(iv.mpf(e)**2-x**2)
        drop = x**2-iv.mpf(c)**2
        projection += scale*iv.mpf([max(0, drop.a), max(0, drop.b)])
        retained += scale*y**2
    return dict(entry_norm_Pa=norms, offline_drop_J=_out(off),
                projection_drop_J=_out(projection), retained_J=_out(retained))


def solve(*, events, maximum_rate_per_s):
    """Independent departures with known exit norms. No heat conversion assumed."""
    if not isinstance(events, list) or not events:
        raise ValueError("expected nonempty events")
    limit = _number(maximum_rate_per_s)
    rows = [_event(row) for row in events]
    iv = MPIntervalContext()
    iv.prec = 192
    low, high = iv.mpf(0), iv.mpf(limit)
    reset = all(row[-2] == 0 for row in rows)
    result = dict(reset_possible=reset, reset=_budget(iv, rows, None),
                  carried=_budget(iv, rows, 0))
    for t, e, c, _, _, l, u in rows:
        # l <= min(c, e exp(-r t)) <= u. A saturated reading can
        # constrain the rate from above without giving a lower bound.
        if l > min(c, e) or (not u and min(c, e)):
            return dict(**result, status="excluded")
        if u < min(c, e):
            bound = iv.log(iv.mpf(e)/u)/t
            low = iv.mpf([max(low.a, bound.a), max(low.b, bound.b)])
        if l:
            bound = iv.log(iv.mpf(e)/l)/t
            high = iv.mpf([min(high.a, bound.a), min(high.b, bound.b)])
    if low.a > high.b:
        return dict(**result, status="excluded")
    result["outer_per_s"] = [_out(low)[0], _out(high)[1]]
    start, stop = _out(low)[1], _out(high)[0]
    if start > stop:
        return dict(**result, status="unresolved")
    rate = start+(stop-start)/2
    rate = min(stop, max(start, rate))
    return dict(**result, status="witness", inner_per_s=[start, stop],
                rate_per_s=rate, witness=_budget(iv, rows, rate))
