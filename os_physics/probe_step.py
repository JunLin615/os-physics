"""Independent two-path thermometer calibration from a uniform input step.

Window fits can also specify initial path states. Samples are in K and times are in s.
All fits allow one constant offset and one unknown positive step amplitude.
See docs/panel_calibration_grid.md for assumptions and reproducible controls.
"""
import argparse
from fractions import Fraction as F
import json
import math
import sys

from mpmath.ctx_iv import MPIntervalContext

from .panel_partition import _range

__all__ = ["infer", "infer_window", "fit_paths", "cover_paths", "fit_windows", "cover_shift", "cover_lags", "solve"]


def _bounds(x):
    """Enlarge the floating presentation of each high-precision endpoint."""
    return [math.nextafter(float(x.a), -math.inf), math.nextafter(float(x.b), math.inf)]


def infer(samples_K, period_s, error_K):
    """Necessary intervals under a positive step, exact trigger and common gain."""
    if (len(samples_K) < 5 or not 0 < period_s < math.inf or not 0 <= error_K < math.inf
            or not all(map(math.isfinite, samples_K))):
        raise ValueError("need at least five finite samples, positive period and nonnegative error")
    iv = MPIntervalContext()
    iv.dps = 45
    noise = iv.mpf([-error_K, error_K])
    data = [iv.mpf(t)+noise for t in samples_K]
    differences = [v-u for u, v in zip(data, data[1:])]
    a, b, c, d = differences[:4]
    determinant = a*c-b*b
    result = dict(determinant_K2=_bounds(determinant))
    if any(t.b <= 0 for t in differences) or determinant.b < 0:
        return dict(result, incompatible="need increasing response and nonnegative determinant")
    if determinant.a <= 0:
        return dict(result, unresolved="cannot separate two active paths")
    # d[n+2] = S*d[n+1] - P*d[n]. S and P are pole sum and product.
    s = (a*d-b*c)/determinant
    p = (b*d-c*c)/determinant
    discriminant = s*s-4*p
    if discriminant.b <= 0:
        return dict(result, incompatible="positive determinant requires distinct real poles")
    if discriminant.a <= 0:
        return dict(result, unresolved="pole intervals not separated")
    root = iv.sqrt(discriminant)
    x, y = (s-root)/2, (s+root)/2
    if x.b <= 0 or y.a >= 1:
        return dict(result, incompatible="poles outside the open unit interval")
    if x.a <= 0 or y.b >= 1:
        return dict(result, unresolved="pole uncertainty reaches zero or one")
    # Recover the *undifferenced* step amplitudes before normalizing.
    fast = (a*y-b)/(1-x)
    slow = (b-a*x)/(1-y)
    if fast.b <= 0 or slow.b <= 0:
        return dict(result, incompatible="need two positive amplitudes")
    if fast.a <= 0 or slow.a <= 0:
        return dict(result, unresolved="amplitude uncertainty reaches zero")
    weight = 1/(1+slow/fast)
    first, second = (-period_s/iv.log(z) for z in (x, y))
    result.update(fast_s=_bounds(first), slow_s=_bounds(second),
                  fast_weight=_bounds(weight), spread_s=_bounds((second-first)/2))
    # Later samples do not enter the pole recovery. Test the recurrence locally.
    residuals = [differences[i]-s*differences[i-1]+p*differences[i-2]
                 for i in range(4, len(differences))]
    result["holdout_residuals_K"] = list(map(_bounds, residuals))
    if any(r.a > 0 or r.b < 0 for r in residuals):
        result["incompatible"] = "later sample violates step recurrence"
    return result


def attenuation(iv, tau, start, duration):
    """Average exp(-age/tau) over the first rectangular exposure."""
    value = iv.exp(-start/tau)
    if duration == 0:
        return value
    u = duration/tau
    return value*(-iv.expm1(-u))/u


def infer_window(record, delay_s=(0., 0.), width_s=(0., 0.)):
    """Interpret the same apparent amplitudes under another acquisition schedule."""
    for a, b in (delay_s, width_s):
        if not 0 <= a <= b < math.inf:
            raise ValueError("ordered nonnegative delay and width limits required")
    apparent = infer(**record)
    result = dict(apparent=apparent, delay_s=delay_s, width_s=width_s)
    if "incompatible" in apparent or "unresolved" in apparent:
        return dict(result, **{k: apparent[k] for k in ("incompatible", "unresolved")
                               if k in apparent})
    q = apparent["fast_weight"]
    if not 0 < q[0] <= q[1] < 1 or min(apparent[k][0] for k in ("fast_s", "slow_s")) <= 0:
        return dict(result, unresolved="floating presentation reached a path boundary")
    iv = MPIntervalContext()
    iv.dps = 45
    a, b = apparent["fast_s"], apparent["slow_s"]
    # The ratio is a slow-tail-weighted mean of a decreasing
    # exponential. It decreases with both common delay and duration.
    def attenuation_ratio(i):
        def factor(t):
            return attenuation(iv, iv.mpf(t), delay_s[i], width_s[i])
        return factor(a[1-i])/factor(b[i])

    lower = attenuation_ratio(1)
    upper = attenuation_ratio(0)
    ratio = 1/iv.mpf(q)-1
    w = 1/(1+ratio*iv.mpf([lower.a, upper.b]))
    # The true fast fraction is at least the apparent one. Delay and
    # averaging suppress the faster tail more than the slower tail.
    lo, hi = max(q[0], _bounds(w)[0]), min(1., _bounds(w)[1])
    mean_low = iv.mpf(hi)*a[0]+(1-iv.mpf(hi))*b[0]
    mean_high = iv.mpf(lo)*a[1]+(1-iv.mpf(lo))*b[1]
    return dict(result, fast_weight=[lo, hi],
                mean_s=[_bounds(mean_low)[0], _bounds(mean_high)[1]])


def response_box(period_s, count, mean_s, spread_s, weight):
    """Outer step shapes at fixed mean, over a rectangle of half spacings and weights."""
    if not (len(spread_s) == len(weight) == 2 and 0 < period_s < math.inf and 0 < mean_s < math.inf
            and 0 <= spread_s[0] <= spread_s[1] < math.inf and 0 <= weight[0] <= weight[1] <= 1):
        raise ValueError("check period, mean, half spacings and weights")
    ctx = MPIntervalContext()
    ctx.dps = 45
    w, d = ctx.mpf(list(weight)), ctx.mpf(list(spread_s))
    fast, slow = mean_s-2*(1-w)*d, mean_s+2*w*d
    if fast.a <= 0:
        raise ValueError("need positive fast lag everywhere")
    rows = [(F(0), F(0))]
    for i in range(1, count):
        age = i*ctx.mpf(period_s)
        x, y = 1-ctx.exp(-age/fast), 1-ctx.exp(-age/slow)
        # For fixed lags the step is increasing with the fast weight.
        low = weight[0]*x+(1-ctx.mpf(weight[0]))*y
        high = weight[1]*x+(1-ctx.mpf(weight[1]))*y
        rows.append((max(F(0), F(_bounds(low)[0])), min(F(1), F(_bounds(high)[1]))))
    return rows


def fit(samples_K, error_K, shapes):
    """Outer amplitude interval, then a verified sufficient common witness if possible."""
    if (len(samples_K) != len(shapes) or len(samples_K) < 2 or not 0 <= error_K < math.inf
            or not all(map(math.isfinite, samples_K))):
        raise ValueError("check sample count, readings and error")
    e = F(error_K)
    values = list(map(F, samples_K))
    # Every lower offset bound must be below every upper offset bound.
    def limits(inner):
        lo, hi = F(0), None
        for i, (a, b) in enumerate(shapes):
            for j, (c, d) in enumerate(shapes):
                coefficient = b-c if inner else a-d
                rhs = values[i]-values[j]+2*e
                if coefficient > 0:
                    hi = rhs/coefficient if hi is None else min(hi, rhs/coefficient)
                elif coefficient < 0:
                    lo = max(lo, rhs/coefficient)
                elif rhs < 0:
                    return None
        if hi is not None and (hi <= 0 or lo > hi):
            return None
        return lo, hi

    outer = limits(False)
    if outer is None:
        return dict(excluded=True)
    lo, hi = outer
    result = dict(excluded=False, amplitude_K=[_range([lo])[0],
                                              None if hi is None else _range([hi])[1]])
    inner = limits(True)
    if inner is None:
        return dict(result, unresolved="no uniform witness")
    lo, hi = inner
    amp = (lo+hi)/2 if hi is not None else lo+1
    # An endpoint can appear to fail a replay after rounding K values
    # near a 300 K baseline. Keep the exact witness centered when possible.
    floor = max(v-e-amp*a for v, (a, _) in zip(values, shapes))
    ceiling = min(v+e-amp*b for v, (_, b) in zip(values, shapes))
    offset = (floor+ceiling)/2
    if not all(v-e <= offset+amp*a <= offset+amp*b <= v+e
               for v, (a, b) in zip(values, shapes)):
        raise ArithmeticError("unverified calibration witness")
    return dict(result, witness=dict(amplitude_K=str(amp), baseline_K=str(offset)))


def fit_paths(record, mean_s, spread_s, weight):
    """Check a rectangle of half spacings and weights at a fixed mean delay."""
    data = record["samples_K"]
    if len(data) < 5:
        raise ValueError("need at least five samples")
    shapes = response_box(record["period_s"], len(data), mean_s, spread_s, weight)
    return dict(mean_s=mean_s, spread_s=spread_s, fast_weight=weight,
                first_five=fit(data[:5], record["error_K"], shapes[:5]),
                full=fit(data, record["error_K"], shapes))


def cover_paths(record, mean_s, spread_s=(0., .0014), weight=(0., 1.), levels=6):
    """Bisect unresolved rectangles. Only prune on a sufficient test."""
    if type(levels) is not int or levels < 0:
        raise ValueError("need a nonnegative subdivision depth")
    data = record["samples_K"]
    if len(data) < 5:
        raise ValueError("need at least five samples")
    pending = [(spread_s, weight, 0)]
    counts = [0]*(levels+1)
    remaining = []
    while pending:
        d, w, depth = pending.pop()
        rows = response_box(record["period_s"], len(data), mean_s, d, w)
        result = fit(data, record["error_K"], rows)
        if result["excluded"]:
            counts[depth] += 1
            continue
        children = [(da, wa) for da in halves(d) for wa in halves(w)]
        if depth == levels or len(children) == 1 or "witness" in result:
            remaining.append(dict(depth=depth, spread_s=d, fast_weight=w, **result))
            continue
        pending.extend((da, wa, depth+1) for da, wa in children)
    out = dict(mean_s=mean_s, spread_s=spread_s, fast_weight=weight, levels=levels,
               excluded_by_depth=counts, excluded=not remaining, retained=remaining,
               witnesses=sum("witness" in row for row in remaining))
    if remaining:
        out["outer"] = {key: [min(r[key][0] for r in remaining),
                              max(r[key][1] for r in remaining)]
                        for key in ("spread_s", "fast_weight")}
    return out


def halves(pair):
    a, b = pair
    middle = a+(b-a)/2
    return [(a, middle), (middle, b)] if a < middle < b else [pair]


def rise(ctx, tau, start, width):
    """Mean normalized step, zero before trigger. Integrate only positive ages."""
    s, h = ctx.mpf(start), ctx.mpf(width)
    if not width:
        return 1-ctx.exp(-s/tau) if start > 0 else ctx.mpf(0)
    if start <= -width:
        return ctx.mpf(0)
    if start < 0:
        return (s+h+tau*ctx.expm1(-(s+h)/tau))/h
    return 1+ctx.exp(-s/tau)*ctx.expm1(-h/tau)*tau/h


def _ramp(ctx, tau, start, width, rise_s):
    """Average a causal step over a uniform distribution of trigger delays."""
    if not rise_s:
        return rise(ctx, tau, start, width)
    s, h, r = map(ctx.mpf, (start, width, rise_s))

    def primitive(t):
        # Integrate the causal step once for point reads and twice for windows.
        if t.b <= 0:
            return ctx.mpf(0)
        if t.a < 0:
            t = ctx.mpf([0, t.b])
        first = t+tau*ctx.expm1(-t/tau)
        return t*t/2-tau*first if width else first

    if not width:
        return (primitive(s)-primitive(s-r))/r
    return (primitive(s+h)-primitive(s)-primitive(s+h-r)+primitive(s-r))/(h*r)


def adjustable(data, error, inside, outer):
    """Verify attainable responses within independently variable windows."""
    if "witness" in outer or outer["excluded"] or any(a > b for a, b in inside):
        return outer
    lo, hi = outer["amplitude_K"]
    amplitude = (F(lo)+F(hi))/2 if hi is not None else F(lo)+1
    baseline = max(F(v)-F(error)-amplitude*b for v, (_, b) in zip(data, inside))
    targets = []
    for y, (a, b) in zip(data, inside):
        target = max(a, (F(y)-F(error)-baseline)/amplitude)
        if target > b or abs(baseline+amplitude*target-F(y)) > F(error):
            return outer
        targets.append(str(target))
    outer["uniform_unresolved"] = outer.pop("unresolved")
    return dict(outer, adjustable_witness=dict(amplitude_K=str(amplitude),
                                              baseline_K=str(baseline), targets=targets))


def _window_shapes(windows, mean_s, spread_s, weight, rise_s, initial_fractions, pulse_s, lag_scales):
    """Enclose window responses before applying any data or fitting constraints."""
    if pulse_s is not None and not (0 < pulse_s < math.inf and pulse_s >= rise_s):
        raise ValueError("pulse must be positive and at least as long as rise")
    if len(initial_fractions) != 2 or not all(0 <= c <= 1 for c in initial_fractions):
        raise ValueError("expected two initial fractions in [0, 1]")
    if not 0 <= rise_s < math.inf:
        raise ValueError("expected nonnegative finite input rise")
    if not (0 < mean_s < math.inf and 0 <= spread_s < math.inf and 0 <= weight <= 1):
        raise ValueError("check mean, half spacing and fast fraction")
    ctx = MPIntervalContext()
    ctx.dps = 45
    w, d = ctx.mpf(weight), ctx.mpf(spread_s)
    fast, slow = mean_s-2*(1-w)*d, mean_s+2*w*d
    if fast.a <= 0:
        raise ValueError("need positive path lags")
    if lag_scales is not None:
        if len(lag_scales) != 2 or any(len(z) != 2 or not 0 < z[0] <= z[1] < math.inf
                                       for z in lag_scales):
            raise ValueError("expected two ordered positive lag scale intervals")
        fast *= ctx.mpf(list(lag_scales[0]))
        slow *= ctx.mpf(list(lag_scales[1]))

    def path(tau, t, h, ramp):
        if lag_scales is None:
            return _ramp(ctx, tau, t, h, ramp)
        # Each causal step decreases with tau. Both rectangular integrations
        # preserve this order. Evaluate before subtracting any delayed term.
        return ctx.mpf([_ramp(ctx, tau.b, t, h, ramp).a,
                        _ramp(ctx, tau.a, t, h, ramp).b])

    shapes, inside = [], []
    for (a, b), (u, v) in windows:
        if not -math.inf < a <= b < math.inf or not 0 <= u <= v < math.inf:
            raise ValueError("check window start and duration limits")

        def read(t, h):
            return w*path(fast, t, h, rise_s)+(1-w)*path(slow, t, h, rise_s)

        if any(initial_fractions) or pulse_s is not None:
            # The initial contribution decreases even while the input rises.
            # Separate extrema give an outer enclosure. Actual endpoints
            # enclose an attainable interval by continuity, in either order.
            cf, cs = initial_fractions

            def tail(t, h):
                decay = (w*cf*(1-path(fast, t, h, 0.))
                         +(1-w)*cs*(1-path(slow, t, h, 0.)))
                if pulse_s is None:
                    return decay
                # Subtract the delayed copy. Enclose t - pulse_s before
                # converting back to float, including at switch crossings.
                lo, hi = _range([F(t)-F(pulse_s)])
                fall = ctx.mpf([read(lo, h).a, read(hi, h).b])
                return decay-fall

            left, right = read(a, u), read(b, v)
            early, late = tail(a, u), tail(b, v)
            x, y = _bounds(left+early), _bounds(right+late)
            if pulse_s is not None and F(a) >= F(pulse_s)+F(rise_s):
                # Once the input vanishes each nonnegative state decays.
                # Both later starts and longer windows lower the mean.
                shapes.append((max(0., y[0]), min(1., x[1])))
            else:
                shapes.append((max(0., _bounds(left+late)[0]), min(1., _bounds(right+early)[1])))
            inside.append((F(min(x[1], y[1])), F(max(x[0], y[0]))))
            continue

        # Uniform exposure is an average of the monotone step at t+h*U.
        low = _bounds(read(a, u))
        high = _bounds(read(b, v))
        shapes.append((max(0., low[0]), min(1., high[1])))
        inside.append((F(low[1]), F(high[0])) if b > -v else (F(0), F(0)))

    return shapes, inside


def fit_windows(record, mean_s, spread_s, weight, rise_s=0., initial_fractions=(0., 0.),
                pulse_s=None, lag_scales=None):
    """Check nominal paths with optional separate lag multipliers and a known linear input rise in physical seconds."""
    windows = record["windows_s"]
    if len(windows) < 5 or len(windows) != len(record["samples_K"]):
        raise ValueError("match at least five windows and readings")
    shapes, inside = _window_shapes(windows, mean_s, spread_s, weight, rise_s,
                                    initial_fractions, pulse_s, lag_scales)
    exact = [(F(a), F(b)) for a, b in shapes]
    data = record["samples_K"]

    def compare(n):
        result = fit(data[:n], record["error_K"], exact[:n])
        return adjustable(data[:n], record["error_K"], inside[:n], result)

    return dict(mean_s=mean_s, spread_s=spread_s, fast_weight=weight, responses=shapes,
                **({"rise_s": rise_s} if rise_s else {}),
                **({"initial_fractions": initial_fractions} if any(initial_fractions) else {}),
                **({"pulse_s": pulse_s} if pulse_s is not None else {}),
                **({"lag_scales": lag_scales} if lag_scales is not None else {}),
                first_five=compare(5), full=compare(len(data)))


def shifted(record, lo, hi, rates=(1, 1)):
    """Enclose the affine clock on each start and duration, including negative starts."""
    ranges = []
    for (a, b), (h, k) in record["windows_s"]:
        if not a == b or not h == k or h < 0:
            raise ValueError("use fixed nominal starts and nonnegative durations")
        starts = [F(a)*r for r in rates]
        ranges.append([_range([min(starts)+lo, max(starts)+hi]), _range([F(h)*r for r in rates])])
    return dict(record, windows_s=ranges)


def cover_shift(record, mean_s, spread_s, weight, shifts=(-.0002, .0002), levels=10,
                rates=(1, 1), rise_s=0., initial_fractions=(0., 0.),
                pulse_s=None, companions=(), lag_scales=None):
    """Cover one affine clock across runs with independent offsets and gains."""
    runs = [(record, rise_s, initial_fractions, pulse_s)]
    if not isinstance(companions, (list, tuple)):
        raise ValueError("companions must be a list")
    for item in companions:
        if (not isinstance(item, dict) or "record" not in item or
                set(item)-{"record", "rise_s", "initial_fractions", "pulse_s"} or
                not isinstance(item["record"], dict) or
                set(item["record"]) != {"windows_s", "samples_K", "error_K"}):
            raise ValueError("invalid companion window record or source options")
        runs.append((item["record"], item.get("rise_s", 0.),
                     item.get("initial_fractions", (0., 0.)), item.get("pulse_s")))
    lo, hi = shifts
    if (type(levels) is not int or levels < 0 or not -math.inf < lo <= hi < math.inf):
        raise ValueError("ordered finite shifts and nonnegative depth required")
    if len(rates) != 2 or not 0 < rates[0] <= rates[1] < math.inf:
        raise ValueError("expected positive ordered clock scale limits")
    rate_box = tuple(map(F, rates))
    affine = rate_box != (1, 1)
    span = max((abs(F(t))+F(h) for run, *_ in runs
                for (t, _), (h, _) in run["windows_s"]), default=F(0))
    pending = [(F(lo), F(hi), *rate_box, 0)]
    excluded = [0]*(levels+1)
    retained = []

    def check(a, b, x, y):
        rows = [fit_windows(shifted(run, a, b, (x, y)), mean_s, spread_s, weight,
                            ramp, initial, pulse, lag_scales)["full"]
                for run, ramp, initial, pulse in runs]
        if len(rows) == 1:
            return rows[0]
        if all("witness" in r for r in rows):
            return dict(excluded=False, witness=dict(runs=[r["witness"] for r in rows]))
        return dict(excluded=any(r["excluded"] for r in rows))

    while pending:
        a, b, x, y, depth = pending.pop()
        row = check(a, b, x, y)
        if row["excluded"]:
            excluded[depth] += 1
            continue
        interval = dict(shift_s=list(map(str, (a, b))), depth=depth)
        if affine:
            interval["rate"] = list(map(str, (x, y)))
        if "witness" in row:
            retained.append(dict(interval, uniform=row["witness"]))
        elif depth < levels and (a < b or x < y):
            # Split the dimension with the greater possible time displacement.
            if (y-x)*span > b-a or a == b:
                mid = (x+y)/2
                pending.extend([(a, b, mid, y, depth+1), (a, b, x, mid, depth+1)])
            else:
                mid = (a+b)/2
                pending.extend([(mid, b, x, y, depth+1), (a, mid, x, y, depth+1)])
        else:
            # Only a uniform result on an outward-rounded point interval
            # certifies one shared clock. Ignore independent adjustable fits.
            points = []
            for t in sorted({a, (a+b)/2, b}):
                for rate in sorted({x, (x+y)/2, y}):
                    result = check(t, t, rate, rate)
                    if "witness" in result:
                        point = dict(shift_s=str(t), **result["witness"])
                        if affine:
                            point["rate"] = str(rate)
                        points.append(point)
            retained.append(dict(interval, points=points, unresolved=True))
    output = dict(mean_s=mean_s, spread_s=spread_s, fast_weight=weight, shifts_s=shifts,
                  excluded_by_depth=excluded, excluded=not retained, retained=retained,
                  feasible_witness=any("uniform" in r or r.get("points") for r in retained))
    if lag_scales is not None:
        output["lag_scales"] = lag_scales
    if pulse_s is not None:
        output["pulse_s"] = pulse_s
    if any(initial_fractions):
        output["initial_fractions"] = initial_fractions
    if rise_s:
        output["rise_s"] = rise_s
    if affine:
        output["rates"] = rates
    return output


def cover_lags(record, lag_scales, lag_levels=6, **options):
    """Partition physical lag scales. Each accepted leaf has a shared clock."""
    if type(lag_levels) is not int or lag_levels < 0:
        raise ValueError("expected nonnegative lag depth")
    pending = [(lag_scales, 0)]
    leaves = []
    counts = dict(excluded=0, feasible=0, unresolved=0)
    while pending:
        box, depth = pending.pop()
        result = cover_shift(record, lag_scales=box, **options)
        leaf = dict(lag_scales=box, depth=depth)
        if result["excluded"]:
            state = "excluded"
        elif result["feasible_witness"]:
            state = "feasible"
            for cell in result["retained"]:
                if "uniform" in cell:
                    leaf["clock"] = cell
                    break
                if cell["points"]:
                    leaf["clock"] = cell["points"][0]
                    break
        else:
            state = "unresolved"
            if depth < lag_levels:
                # Share the exact same floating split endpoint. Adjacent
                # binary64 values cannot be split further on this axis.
                choices = []
                for i, (a, b) in enumerate(box):
                    m = a+(b-a)/2
                    if a < m < b:
                        choices.append(((b-a)/b, i, m))
                if choices:
                    _, i, mid = max(choices)
                    a, b = box[i]
                    for interval in ([mid, b], [a, mid]):
                        child = list(box)
                        child[i] = interval
                        pending.append((child, depth+1))
                    continue
        counts[state] += 1
        leaves.append(dict(leaf, state=state))
    return dict(counts=counts, leaves=leaves, feasible_witness=bool(counts["feasible"]),
                excluded=counts["excluded"] == len(leaves))


_OPERATIONS = {
    "infer": lambda record: infer(**record),
    "infer_window": infer_window,
    "fit_paths": fit_paths,
    "cover_paths": cover_paths,
    "fit_windows": fit_windows,
    "cover_shift": cover_shift,
    "cover_lags": cover_lags,
}


def solve(request):
    """Run one calibration check. Keep the original observation record separate from options."""
    def validate_numbers(value):
        if isinstance(value, dict):
            for item in value.values():
                validate_numbers(item)
        elif isinstance(value, (list, tuple)):
            for item in value:
                validate_numbers(item)
        elif type(value) not in (float, int) or not math.isfinite(value):
            raise ValueError("expected finite numeric calibration inputs")

    operation = request["operation"]
    if operation not in _OPERATIONS:
        raise ValueError(f"unknown probe operation {operation!r}")
    if set(request)-{"operation", "record", "options"}:
        raise ValueError("expected operation, record and optional options")
    record, options = request["record"], request.get("options", {})
    timing = "windows_s" if operation in {"fit_windows", "cover_shift", "cover_lags"} else "period_s"
    if set(record) != {"samples_K", "error_K", timing}:
        raise ValueError(f"expected samples_K, error_K and {timing} in record")
    if not isinstance(options, dict):
        raise ValueError("expected an options object")
    validate_numbers(record)
    validate_numbers(options)
    return _OPERATIONS[operation](record, **options)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", default="-", help="JSON request, stdin by default")
    parser.add_argument("--list", action="store_true", help="list available operations")
    args = parser.parse_args(argv)
    if args.list:
        print(json.dumps(list(_OPERATIONS)))
        return
    try:
        if args.file == "-":
            request = json.load(sys.stdin)
        else:
            with open(args.file, encoding="utf8") as source:
                request = json.load(source)
        print(json.dumps(solve(request), allow_nan=False))
    except (OSError, KeyError, IndexError, TypeError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
