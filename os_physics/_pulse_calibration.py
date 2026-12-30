"""One positive gain and one additive energy baseline for all pulse windows."""
from fractions import Fraction as Q
from itertools import chain

from scipy.optimize import linprog

from .pulse_reference import _number, _outward, scalar_pulse


def parse(calibration, kernels, specs):
    if not isinstance(calibration, dict) or set(calibration) != {"gain", "baseline_J"}:
        raise ValueError("window calibration requires gain and baseline_J ranges")

    def bounds(pair):
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError("use a pair of lower and upper calibration limits")
        lo, hi = map(_number, pair)
        if lo > hi:
            raise ValueError("inverted calibration limits")
        return lo, hi

    gain = bounds(calibration["gain"])
    if gain[0] <= 0:
        raise ValueError("positive calibration gain required")
    exposure = {}
    for name in kernels:
        gates = specs[name]["windows_s"]
        factors = specs[name].get("window_gains", [1]*len(gates))
        exposure[name] = sum((_number(b)-_number(a))*_number(f)
                             for (a, b), f in zip(gates, factors, strict=True))
    return gain, bounds(calibration["baseline_J"]), exposure


def _calibrate(model, intervals, gain, baseline, exposure):
    """Eliminate the shared baseline at one rational density."""
    lower, upper = [(baseline[0], Q())], [(baseline[1], Q())]
    constraints = []
    for name, prediction in model.items():
        for i, sign in enumerate((-1, 1)):
            # c*g + d*B <= r, including the whole prediction bracket.
            c, d, r = sign*prediction[i], sign*exposure[name], sign*intervals[name][i]
            if d:
                (upper if d > 0 else lower).append((r/d, -c/d))
            else:
                constraints.append((c, r))
    lo, hi = gain
    pairs = ((b-y, x-a) for a, b in lower for x, y in upper)
    for slope, limit in chain(constraints, pairs):
        if slope > 0:
            hi = min(hi, limit/slope)
        elif slope < 0:
            lo = max(lo, limit/slope)
        elif limit < 0:
            return None
    if hi < lo:
        return None
    g = (lo+hi)/2
    low = max(a+b*g for a, b in lower)
    high = min(a+b*g for a, b in upper)
    return g, (low+high)/2


def propose(kernels, intervals, shape, gain, baseline, exposure):
    """Absorb gain into masses. Recheck all reported witnesses rationally."""
    from ._pulse_fit import _predict

    a, b, ceiling = shape
    width = (b-a)/8
    centers = [a+width*Q(2*j+1, 2) for j in range(8)]
    pair = scalar_pulse(1, 0, 1, b-a, [0, b-a], -a, ceiling)
    responses = {}
    rows, rhs = [], []
    for name, kernel in kernels.items():
        terms, _, radius = kernel
        unit = terms, (a, b, 1/width), radius
        values = [_predict(unit, [(j*width, (j+1)*width)]) for j in range(8)]
        values.extend(_predict(kernel, pair[key]["windows_s"]) for key in ("center", "edges"))
        responses[name] = values
        for i, sign in enumerate((-1, 1)):
            rows.append([float(sign*v[i]) for v in values]+[float(sign*exposure[name]), -1.])
            rhs.append(float(sign*intervals[name][i]))
    # The histogram component must satisfy the rate limit on its own.
    # The other two unit densities are already admissible.
    cap = min(Q(1), ceiling*width)
    for j in range(8):
        rows.append([float(int(j == k)-cap) for k in range(8)]+[0.]*4)
        rhs.append(0.)
    for sign, bound in zip((-1, 1), gain):
        rows.append([sign]*10+[0., 0.])
        rhs.append(float(sign*bound))
    opt = linprog([0.]*11+[1.], rows, rhs,
                  [[float(t/(b-a)) for t in centers]+[0.]*4], [0.],
                  bounds=[(0., None)]*10+[tuple(map(float, baseline)), (None, None)])
    if not opt.success:
        return None, None
    multipliers = opt.ineqlin.marginals[:2*len(kernels)]
    direction = dict(zip(kernels, map(float, multipliers[::2]-multipliers[1::2])))
    total = sum(opt.x[:10])
    if total <= 0:
        return None, direction
    masses = [Q(float(x/total)).limit_denominator(10**6) for x in opt.x[:10]]
    if (sum(masses) != 1 or min(masses) < 0 or max(masses[:8]) > cap*sum(masses[:8])
            or sum(t*m for t, m in zip(centers, masses[:8], strict=True))):
        return None, direction
    model = {name: tuple(sum(v[i]*m for v, m in zip(values, masses, strict=True))
                         for i in range(2)) for name, values in responses.items()}
    fit = _calibrate(model, intervals, gain, baseline, exposure)
    if fit is None:
        return None, direction
    g, zero = fit
    predictions = {}
    for name, values in model.items():
        lo, hi = (g*x+zero*exposure[name] for x in values)
        if not intervals[name][0] <= lo <= hi <= intervals[name][1]:
            return None, direction
        predictions[name] = list(_outward((lo, hi)))
    return dict(gain=str(g), baseline_J=str(zero), predictions_J_s=predictions,
                equal_bin_masses=[str(m) for m in masses[:8]],
                center_fraction=str(masses[8]), edge_fraction=str(masses[9])), None
