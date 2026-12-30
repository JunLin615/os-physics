"""One unknown pulse shape shared by modal contributions to a signed reading."""
from fractions import Fraction
from math import fsum

import numpy as np


def _upper(x, y):
    """Upper hull at zero for a probability measure of zero mean."""
    hull = []
    for a, b in zip(x, y, strict=True):
        while len(hull) >= 2:
            u, v = hull[-2]
            p, q = hull[-1]
            if (q-v)*(a-p) > (b-q)*(p-u):
                break
            hull.pop()
        hull.append((a, b))
    for (a, b), (c, d) in zip(hull, hull[1:]):
        if a <= 0 <= c:
            return (c*b-a*d)/(c-a)
    raise ArithmeticError("unresolved pulse mean")


def _limited(x, y, rate):
    """Continuous upper dual for a capped density of zero mean."""
    from scipy.optimize import linprog
    from scipy.sparse import eye, hstack

    upper = _upper(x, y)
    if rate is None or not np.any(y):
        return upper
    width = np.diff(x)
    mass = rate*(np.r_[0., width]+np.r_[width, 0.])/2
    # Fit an affine majorant with paid positive residual at the knots.
    # Work in scaled units. Re-evaluate the proposed line continuously.
    scale = max(abs(y))
    t = x/max(abs(x))
    A = hstack((-np.ones((len(t), 1)), -t[:, None], -eye(len(t))))
    result = linprog(np.r_[1., 0., mass], A_ub=A, b_ub=-y/scale,
                     bounds=[(None, None)]*2+[(0., None)]*len(t))
    if not result.success:
        raise ArithmeticError("unresolved capped pulse dual")
    b, m = result.x[:2]*scale
    r = y-b-m*t
    # Exact positive area of a linear segment, including an interior cut.
    left, right = r[:-1], r[1:]
    height = np.maximum(0., left)+np.maximum(0., right)
    cut = ((left < 0) & (right > 0)) | ((left > 0) & (right < 0))
    height[cut] *= height[cut]/abs(left[cut]-right[cut])
    return min(upper, b+rate*(width @ height)/2)


def _profile(lo, hi, ceiling, terms, panels):
    if lo == 0 or hi == 0:
        return np.zeros(2)
    x = np.unique(np.r_[np.linspace(float(lo), float(hi), panels+1), 0.])
    from scipy.special import hyp1f1

    # A waveform has unit mass and zero relative mean. Remove the constant
    # and linear parts analytically, before combining modes. For each rate
    # store the signed second derivative at the end of largest magnitude.
    second = {}
    for age, rates, weights, end, area in terms:
        peak = np.where(rates >= 0, x[-1], x[0])
        coeff = weights*rates*(rates*end-area)*np.exp(-np.maximum(age-peak, 0.)*rates)
        for rate, c in zip(rates, coeff, strict=True):
            second.setdefault(rate, []).append(c)
    rates = np.array(list(second))
    amplitudes = np.array([fsum(group) for group in second.values()])
    peak = np.where(rates >= 0, x[-1], x[0])
    z = x[:, None]*rates
    # exp(-r peak) * (exp(r x) - 1 - r x) / r². Avoid division by a
    # small rate, and never form the exponential of a large positive z.
    kernels = np.empty_like(z)
    small = abs(z) <= .5
    i, j = np.nonzero(small)
    kernels[i, j] = (.5*x[i]**2*np.exp(-rates[j]*peak[j])*hyp1f1(1., 3., z[i, j]))
    i, j = np.nonzero(~small)
    kernels[i, j] = ((np.exp(rates[j]*(x[i]-peak[j]))-
                      (1+z[i, j])*np.exp(-rates[j]*peak[j]))/rates[j]/rates[j])
    y = kernels @ amplitudes
    curvature = fsum(abs(c) for c in amplitudes)
    error = curvature*max(np.diff(x))**2/8
    result = np.array([-_limited(x, -y, ceiling)-error, _limited(x, y, ceiling)+error])
    # Each mode after tangent removal is a signed convex remainder.
    # Its mean lies between zero and the endpoint-mixture value, even
    # with a rate limit. Preserve cancellations in the joint hull too.
    pair = (x[-1]*kernels[0]-x[0]*kernels[-1])/(x[-1]-x[0])
    if x[0] == -x[-1]:
        # Symmetric endpoints: factor their Jensen gap as a square.
        distance = abs(rates)*x[-1]
        width = np.divide(-np.expm1(-distance), abs(rates), where=rates != 0,
                          out=np.full_like(rates, x[-1], dtype=float))
        pair = .5*width**2
    extremes = pair*amplitudes
    low = fsum(min(0., v) for v in extremes)
    high = fsum(max(0., v) for v in extremes)
    if not np.isfinite([low, high]).all():
        raise ArithmeticError("nonfinite endpoint mixture")
    # Round the final chord estimates outward. This does not certify
    # the preceding floating-point modal transform.
    if low:
        low = np.nextafter(low, -np.inf)
    if high:
        high = np.nextafter(high, np.inf)
    if ceiling is None and (low == 0. or high == 0.):
        result = np.array([low, high])
    else:
        overlap = np.array([max(low, result[0]), min(high, result[1])])
        if overlap[0] <= overlap[1]:
            result = overlap
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite pulse kernel")
    return result


def collect(groups, segment, labels, modes, index):
    offsets = segment["offsets_s"]
    support = segment.get("support_s")
    if labels is not None and (not isinstance(labels, list) or len(labels) != len(offsets)
                               or any(not isinstance(k, str) or not k.strip() for k in labels)):
        raise ValueError("supply one nonempty waveform identifier per pulse")
    if support is None:
        if labels:
            raise ValueError("shared waveforms require explicit time supports")
        return
    rates, U, f, g = modes
    ceilings = segment.get("max_rate_per_s")
    for j, t in enumerate(offsets):
        key = labels[j] if labels is not None else (index, j)
        a, b = (Fraction(float(x))-Fraction(float(t)) for x in support[j])
        spec = (a, b, None if ceilings is None else float(ceilings[j]))
        old, terms = groups.setdefault(key, (spec, []))
        if old != spec:
            raise ValueError("shared pulses need identical relative supports and rate ceilings")
        weights = np.asarray(segment["impulses_J"][j]) @ U
        terms.append((float(segment["duration_s"])-float(t), rates, weights, f, g))


def envelope(groups, panels, value):
    shifts = [_profile(lo, hi, ceiling, terms, panels) for (lo, hi, ceiling), terms in groups.values()]
    return [value+fsum(s[i] for s in shifts) for i in range(2)]
