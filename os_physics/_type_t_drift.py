"""Type T calibration with independent voltage standards and moving terminal EMF."""

from fractions import Fraction as F

from ._halfplane import clip
from .type_t import _finite, emf, temperature
from .type_t_calibration import _voltage


def _number(value):
    _finite(value)
    return F(value)


def _cut(poly, constraints):
    for a,b,c in constraints:
        if not poly:
            break
        poly = clip(poly, a,b,c)
    return list(dict.fromkeys(poly))


def _standard(t, hot, signal):
    # At h=1/g and z=-offset/g, each calibrated reading bounds the
    # terminal EMF by a pair of functions a+b*h+c*z.
    return t, (hot[0],-signal[1],-1), (hot[1],-signal[0],-1)


def _constraints(rows, ref, rate, offsets):
    yield 0, offsets[1], 1
    yield 0, -offsets[0], -1
    for t, (a,b,c), upper in rows:
        # Global range at the given times. Clamping a Lipschitz path
        # to this range cannot increase its rate.
        yield ref[1]-a, -b, -c
        yield upper[0]-ref[0], upper[1], upper[2]
        for s, _, (d,e,f) in rows:
            yield d-a+rate*abs(t-s), e-b, f-c


def _query(poly, constraints, rows, ref, rate, t):
    # w = z + terminal(t). For fixed h, sum two intervals: the
    # feasible z interval, and terminal bounds independent of z.
    lo, hi = ref
    signal = []
    for s, (a,b,c), (d,e,_) in rows:
        gap = rate*abs(t-s)
        if c:
            signal.extend([(-a+gap,-b,1), (d+gap,e,-1)])
        else:
            lo, hi = max(lo,a-gap), min(hi,d+gap)
    h0, h1 = min(poly)[0], max(poly)[0]
    w0 = min(z for _,z in poly)+lo
    w1 = max(z for _,z in poly)+hi
    rectangle = [(h0,w0),(h1,w0),(h1,w1),(h0,w1)]
    shifted = [(a-c*(lo if c>0 else hi), b, c) for a,b,c in constraints]
    return _cut(rectangle, shifted+signal), shifted+signal, (lo, hi)


def _witness(point, t, constraints, rows, ref, rate):
    h, w = point
    z = max(-(a+b*h) for a,b,c in constraints if c == 1)
    z = max(z, w-ref[1], *(w-upper[0]-rate*abs(s-t) for s,_,upper in rows if not upper[2]))
    knots = sorted({t, *(s for s,_,_ in rows)})
    # Lower cone envelope through the chosen terminal value.
    trace = []
    for u in knots:
        v = max(ref[0], w-z-rate*abs(u-t),
                *(a+b*h+c*z-rate*abs(u-s) for s,(a,b,c),_ in rows))
        trace.append([float(u), float(v)])
    return dict(gain=float(1/h), offset_uV=float(-z/h), terminal_s_uV=trace)


def fit(source, ref, gain, offsets, train, checks, queries, history):
    if (not isinstance(history, dict)
            or history.keys()-{"contrast","shift_s"} != {"times_s","checks_s_C","slew_uV_s"}
            or not isinstance(history["times_s"], dict)
            or not isinstance(history["checks_s_C"], list)):
        raise ValueError("terminal_history requires times_s, checks_s_C and slew_uV_s")
    times = {k:_number(v) for k,v in history["times_s"].items()}
    names = {k for k,_,_ in train+checks}
    rate = _number(history["slew_uV_s"])
    if rate < 0 or names & queries.keys() or times.keys() != names | queries.keys():
        raise ValueError("give nonnegative slew and times for distinct standards, checks and queries")
    contrast = history.get("contrast")
    if contrast is not None:
        if (not isinstance(contrast, dict) or contrast.keys() != {"first","second","panels"}
                or any(not isinstance(contrast[k], str) or contrast[k] not in queries
                       for k in ("first","second")) or contrast["first"] == contrast["second"]
                or type(contrast["panels"]) is not int or contrast["panels"] < 1):
            raise ValueError("contrast requires two distinct named queries and positive panels")
    rows = [_standard(times[k], hot, y) for k,hot,y in train]
    for check in history["checks_s_C"]:
        if not isinstance(check, list) or len(check)!=3:
            raise ValueError("give time and two terminal temperatures in each check")
        lo, hi = _voltage(check[1:])
        rows.append((_number(check[0]), (lo,0,0), (hi,0,0)))
    if "shift_s" in history:
        from ._type_t_clock import fit as clock_fit
        from .type_t_calibration import _interval
        if contrast is not None:
            raise ValueError("contrast requires fixed alignment")
        return clock_fit(source,ref,gain,offsets,rows,checks,queries,times,rate,
                         _interval(history["shift_s"]))
    constraints = list(_constraints(rows, ref, rate, offsets))
    h0,h1 = 1/gain[1], 1/gain[0]
    b0,b1 = offsets
    polygon = _cut([(h0,-b1*h0),(h1,-b1*h1),(h1,-b0*h1),(h0,-b0*h0)], constraints)
    if not polygon:
        return dict(source=source, feasible=False)

    def locus(k):
        return _query(polygon, constraints, rows, ref, rate, times[k])

    results = {}
    for k,signal in queries.items():
        points = locus(k)[0]
        extremes = [fn((y*h+w,(h,w)) for h,w in points)
                    for y,fn in zip(signal,(min,max))]
        bounds = [v for v,_ in extremes]
        supported = emf(-200.) <= bounds[0] and bounds[1] <= emf(400.)
        results[k] = dict(hot_emf_uV=list(map(float,bounds)),
                          hot_C=[temperature(float(v)) for v in bounds] if supported else None,
                          witnesses=[_witness(p,times[k],constraints,rows,ref,rate) for _,p in extremes])
    held = {}
    extra = []
    for k,hot,signal in checks:
        points = locus(k)[0]
        low = min((hot[0]-w)/h for h,w in points)
        high = max((hot[1]-w)/h for h,w in points)
        held[k] = dict(compatible=low<=signal[1] and high>=signal[0],
                       predicted_uV=[float(low),float(high)])
        extra.append(_standard(times[k],hot,signal))
    joint = bool(_cut(polygon,_constraints(rows+extra,ref,rate,offsets))) if checks else None
    result = dict(source=source, feasible=True, queries=results, holdouts=held, joint_compatible=joint,
                  gain=[float(1/max(polygon)[0]),float(1/min(polygon)[0])])
    if contrast is not None:
        from ._type_t_contrast import compare
        keys = [contrast["first"],contrast["second"]]
        result["contrast"] = compare(
            [locus(k) for k in keys], [queries[k] for k in keys],
            rate*abs(times[keys[1]]-times[keys[0]]), contrast["panels"])
    return result
