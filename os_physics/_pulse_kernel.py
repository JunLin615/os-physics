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
    y = np.zeros_like(x)
    second = {}
    for age, rates, weights, end, area in terms:
        # Endpoint response and its integral for a unit pulse. Subtract
        # the centroid response. No division by a vanishing decay rate.
        t = np.maximum(age-x[:, None], 0.)
        z = -t*rates
        phi = np.divide(np.expm1(z), z, out=np.ones_like(z), where=z != 0)
        values = np.exp(z) @ (weights*end)+(t*phi) @ (weights*area)
        y += values-values[x == 0][0]
        peak = np.maximum(np.exp(z[0]), np.exp(z[-1]))
        # Equal decay rates share exactly the same exponential in x.
        # Combine signed second derivatives before taking magnitudes.
        coeff = weights*rates*(rates*end-area)*peak
        for rate, c in zip(rates, coeff, strict=True):
            second.setdefault(rate, []).append(c)
    curvature = fsum(abs(fsum(group)) for group in second.values())
    error = curvature*max(np.diff(x))**2/8
    result = np.array([-_limited(x, -y, ceiling)-error, _limited(x, y, ceiling)+error])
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
