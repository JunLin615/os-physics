"""Average differential Type T voltage over a piecewise linear aperture."""
import math

from scipy.special import roots_legendre

from .type_t import emf, temperature, _finite


def solve(times_s, hot_C, reference_C, weights, compensation_C):
    """One exposure, shared knots, fixed compensation after voltage averaging."""
    offset = emf(compensation_C)
    arrays = (times_s, hot_C, reference_C, weights)
    if (not all(isinstance(x, list) for x in arrays) or len(times_s) < 2
            or not all(len(x) == len(times_s) for x in arrays)):
        raise ValueError("need matching time, temperature and weight lists with at least two knots")
    for x in times_s+weights:
        _finite(x)
    for x in hot_C+reference_C:
        emf(x)
    if not all(a < b for a, b in zip(times_s, times_s[1:])) or not math.isfinite(times_s[-1]-times_s[0]):
        raise ValueError("need increasing times with finite duration")
    if min(weights) < 0 or max(weights) == 0:
        raise ValueError("nonnegative weights with positive area required")
    peak = max(weights)
    normalized = [x/peak for x in weights]
    nodes, mass = roots_legendre(8)
    terms = []
    for i in range(len(times_s)-1):
        if normalized[i] == normalized[i+1] == 0:
            continue
        cuts = {0., 1.}
        for track in (hot_C, reference_C):
            a, b = track[i:i+2]
            if a*b < 0:
                cuts.add(a/(a-b))
        dt = times_s[i+1]-times_s[i]
        cuts = sorted(cuts)
        for lo, hi in zip(cuts, cuts[1:]):
            for node, weight in zip(nodes, mass):
                u = lo+(hi-lo)*(1+float(node))/2
                h, r, w = (track[i]+u*(track[i+1]-track[i])
                           for track in (hot_C, reference_C, normalized))
                scale = dt*(hi-lo)*float(weight)*w/2
                terms.append((scale, h, r, emf(h)-emf(r)))
    area = math.fsum(x[0] for x in terms)
    if not area:
        raise ArithmeticError("aperture too small for time scale")

    def mean(j):
        return math.fsum((x[0]/area)*x[j] for x in terms)

    hot = min(max(hot_C), max(min(hot_C), mean(1)))
    cold = min(max(reference_C), max(min(reference_C), mean(2)))
    wire = mean(3)
    separate = emf(hot)-emf(cold)
    if min(reference_C) == max(reference_C) == compensation_C:
        # Means of the monotone reference curve lie between its endpoints.
        indication = temperature(min(emf(max(hot_C)), max(emf(min(hot_C)), wire+offset)))
        static = hot
    else:
        indication = temperature(wire+offset)
        static = temperature(separate+offset)
    return dict(hot_mean_C=hot, reference_mean_C=cold, mean_rise_K=hot-cold,
                mean_wire_uV=wire, indicated_C=indication, static_C=static,
                nonlinear_change_K=indication-static, compensation_C=compensation_C)
