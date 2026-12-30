"""Check several signed thermal exposures against one unknown pulse density."""
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import linprog

from ._pulse_windows import _exponential, _primitive, _range
from ._shared_pulse import _add, _mul, _point
from .pulse_reference import _number, _outward, scalar_pulse


def _integral(k, cut, right, a, b):
    """Integrate one basis function over relative pulse offsets [a,b]."""
    if cut is None:
        return _mul(_exponential(k*(right-b)), _primitive(k, b-a))
    b = min(b, cut)
    if b <= a:
        return _point(Q())
    if not k:
        return _point((b-a)*(cut-(a+b)/2))
    decay = _mul(_exponential(k*(cut-b)), _primitive(k, b-a))
    return tuple((b-a-x)/k for x in reversed(decay))


def _predict(kernel, windows):
    terms, (a, b, ceiling), radius = kernel
    value = (-radius, radius)
    for left, right in windows:
        for c, k, cut in terms:
            part = _integral(k, cut, b, a+left, a+right)
            value = _add(value, _mul(c, _mul(_point(ceiling), part)))
    return value


def _witness(kernels, intervals, shape):
    """Intersect exact affine restrictions on the weight of the central pulse."""
    a, b, ceiling = shape
    pair = scalar_pulse(1, 0, 1, b-a, [0, b-a], -a, ceiling)
    low, high = Q(), Q(1)
    values = {}
    for name, kernel in kernels.items():
        outer, inner = [_predict(kernel, pair[key]["windows_s"]) for key in ("edges", "center")]
        values[name] = outer, inner
        for i, sign in enumerate((-1, 1)):
            slope = sign*(inner[i]-outer[i])
            limit = sign*(intervals[name][i]-outer[i])
            if slope > 0:
                high = min(high, limit/slope)
            elif slope < 0:
                low = max(low, limit/slope)
            elif limit < 0:
                return None
    if high < low:
        return None
    # Prefer an exactly representable, compact witness when available.
    weight = next((v for v in (Q(), Q(1), Q(1, 2)) if low <= v <= high), (low+high)/2)
    predictions = {name: list(_outward(tuple((1-weight)*x+weight*y
                                             for x, y in zip(outer, inner))))
                   for name, (outer, inner) in values.items()}
    return dict(center_fraction=str(weight), predictions_J_s=predictions)


def _histogram(kernels, intervals, shape, count=8):
    """Propose bin masses, then certify a rational piecewise constant density."""
    a, b, ceiling = shape
    width = (b-a)/count
    centers = [a+width*Q(2*j+1, 2) for j in range(count)]
    cap = min(Q(1), ceiling*width)
    rows, limits, responses = [], [], {}
    for name, (terms, _, radius) in kernels.items():
        # Each column is a full unit mass spread uniformly over its bin.
        # Taking a convex combination counts the trial radius exactly once.
        unit = terms, (a, b, 1/width), radius
        values = [_predict(unit, [(j*width, (j+1)*width)]) for j in range(count)]
        responses[name] = values
        for i, sign in enumerate((-1, 1)):
            row = [sign*(v[i]-intervals[name][i]) for v in values]
            scale = max(map(abs, row))
            if scale:
                rows.append([float(x/scale) for x in row])
                limits.append(0.)

    def verify(masses):
        if (sum(masses) != 1 or any(m < 0 or m > cap for m in masses)
                or sum(m*t for m, t in zip(masses, centers)) != 0):
            return None
        predictions = {}
        for name, values in responses.items():
            low, high = (sum(m*v[i] for m, v in zip(masses, values)) for i in range(2))
            if not intervals[name][0] <= low <= high <= intervals[name][1]:
                return None
            predictions[name] = list(_outward((low, high)))
        return dict(equal_bin_masses=list(map(str, masses)), predictions_J_s=predictions)

    uniform = verify([Q(1, count)]*count)
    if uniform:
        return uniform
    proposal = linprog([0.]*count, rows or None, limits or None,
                       [[1.]*count, [float(t/(b-a)) for t in centers]], [1., 0.],
                       bounds=(0., float(cap)))
    if proposal.success:
        return verify([Q(float(x)).limit_denominator(10**6) for x in proposal.x])
    return None


def _direction(kernels, intervals, shape):
    """Midpoint mass LP suggests a separating direction. It never decides."""
    a, b, ceiling = shape
    points = [a+(b-a)*Q(2*j+1, 64) for j in range(32)]
    rows, rhs = [], []
    for name, (terms, _, radius) in kernels.items():
        def response(t):
            return sum(sum(c)*sum(_exponential(k*(b-t)) if cut is None
                                  else _primitive(k, cut-t))/4 for c, k, cut in terms)

        lower, upper = intervals[name]
        center = (lower+upper)/2
        rows.append([float(response(t)-center) for t in points])
        rhs.append(float((upper-lower)/2+radius))
    scale = max(np.max(np.abs(rows)), max(rhs))
    if not scale or not np.isfinite(scale):
        return None
    matrix = np.array(rows)/scale
    lp = linprog([0.]*32+[1.], np.column_stack([np.vstack([matrix, -matrix]),
                                               -np.ones(2*len(rows))]),
                 np.tile(rhs, 2)/scale,
                 [[1.]*32+[0.], [float(t/(b-a)) for t in points]+[0.]], [1., 0.],
                 bounds=[(0., float(min(1, ceiling*(b-a)/32)))]*32+[(None, None)])
    if not lp.success:
        return None
    first, second = np.split(lp.ineqlin.marginals, 2)
    return dict(zip(kernels, map(float, first-second)))


def _combination(weights, kernels, shape, gain, baseline, exposure):
    """Enclose a signed sum before applying one common calibration."""
    combined = []
    error = Q()
    for name, (terms, _, radius) in kernels.items():
        w = Q(weights[name])
        error += abs(w)*radius
        combined.extend((_mul(_point(w), c), k, cut) for c, k, cut in terms)
    panel, dual = _range(combined, shape, centroid=True)
    lo = max(panel[0], dual[0])-error
    hi = min(panel[1], dual[1])+error
    if lo > hi:
        raise ArithmeticError("inconsistent combined response")
    if exposure is not None:
        duration = sum(Q(weights[name])*exposure[name] for name in kernels)
        lo, hi = _add(_mul(gain, (lo, hi)), _mul(baseline, _point(duration)))
    return lo, hi


def fit(observations, kernels, references, calibration=None, specs=None, contrasts=None):
    shape = next(iter(kernels.values()))[1]
    if not shape[2]:
        raise ValueError("supply at least one finite pulse with support and rate limit")
    held = {k: v for k, v in kernels.items() if k not in observations}
    gain, baseline, exposure = None, None, None
    if calibration is not None or held:
        from ._pulse_calibration import parse, propose
        identity = dict(gain=[1, 1], baseline_J=[0, 0])
        gain, baseline, exposure = parse(identity if calibration is None else calibration, kernels, specs)
        kernels = {k: v for k, v in kernels.items() if k in observations}
    intervals = {}
    report = {}
    for name in kernels:
        row = observations[name]
        if not isinstance(row, dict) or set(row) != {"value_J_s", "error_J_s"}:
            raise ValueError("each observation needs value_J_s and error_J_s")
        x, r = _number(row["value_J_s"]), _number(row["error_J_s"])
        if r < 0:
            raise ValueError("nonnegative absolute window error required")
        intervals[name] = (x-r, x+r)
        lo, hi = references[name][-1]["window_J_s"]["joint"]
        if calibration is not None:
            calibrated = _add(_mul(gain, (Q(lo), Q(hi))), _mul(baseline, _point(exposure[name])))
            lo, hi = _outward(calibrated)
        report[name] = dict(observed_J_s=list(_outward(intervals[name])),
                            model_J_s=[lo, hi], overlap=lo <= x+r and x-r <= hi)
    if not all(row["overlap"] for row in report.values()):
        return dict(status="excluded", windows=report)
    if calibration is None:
        witness = _witness(kernels, intervals, shape) or _histogram(kernels, intervals, shape)
        weights = None if witness else _direction(kernels, intervals, shape)
    else:
        witness, weights = propose(kernels, intervals, shape, gain, baseline, exposure)
    if witness:
        result = dict(status="compatible", windows=report, witness=witness)
        if held:
            from ._pulse_calibration import predict
            result["holdouts"], combined = predict(kernels, intervals, shape, gain, baseline,
                                                   exposure, held, references, contrasts)
            if combined:
                result["holdout_contrasts"] = combined
        return result
    if weights:
        observed = _point(Q())
        for name, interval in intervals.items():
            observed = _add(observed, _mul(_point(Q(weights[name])), interval))
        lo, hi = _combination(weights, kernels, shape, gain, baseline, exposure)
        gap = max(lo-observed[1], observed[0]-hi)
        if gap > 0:
            separator = dict(weights=weights, observed_J_s=list(_outward(observed)),
                             model_J_s=list(_outward((lo, hi))), gap_lower_J_s=_outward((gap, gap))[0])
            return dict(status="excluded", windows=report, separator=separator)
    return dict(status="unresolved", windows=report)
