"""Outer motion ranges from endpoint bands and Lipschitz normal velocity."""
import numpy as np


def _roof(left, right, jump, h):
    """Upper velocity is the lesser of two affine functions in normalized time."""
    start = np.minimum(left, right+jump)
    end = np.minimum(right, left+jump)
    corner = .5+.5*np.divide(end-start, jump, out=np.zeros_like(start), where=jump > 0)
    corner = np.clip(corner, 0., 1.)
    first = np.divide(-start, jump, out=np.zeros_like(start), where=jump > 0)
    second = 1.+np.divide(end, jump, out=np.zeros_like(end), where=jump > 0)

    def primitive(x):
        return h*(start*x+jump*(.5*x*x-np.maximum(x-corner, 0.)**2))

    total = primitive(1.)

    def panel(a, b):
        # Extrema of the primitive are at boundaries or velocity zeros.
        candidates = np.clip(np.stack([first, second]), a, b)
        values = np.vstack((primitive(a), primitive(b), primitive(candidates)))
        peak = np.clip(corner, a, b)
        velocity = np.minimum(start+jump*peak, end+jump*(1.-peak))
        return velocity, values.min(axis=0), values.max(axis=0)
    return total, panel


def envelopes(h, p, v, dp, dv, acceleration, shapes, gap):
    """Return a panel evaluator after checking each node on this interval."""
    jump = acceleration*h
    if np.any(abs(v[1]-v[0]) > jump+dv[0]+dv[1]):
        raise ValueError("velocity bands incompatible with acceleration limit")
    plus, upper = _roof(*(v+dv), jump, h)
    minus, negative = _roof(*(-v+dv), jump, h)
    difference = p[1]-p[0]
    if np.any((difference > plus+dp.sum(axis=0)) | (-difference > minus+dp.sum(axis=0))):
        raise ValueError("position bands incompatible with integrated velocity limits")

    def spatial(lo, hi, error):
        if np.any(lo > hi):
            raise ArithmeticError("inconsistent nodal bounds, check precision and input bands")
        positive, negative = np.maximum(shapes, 0.), np.minimum(shapes, 0.)
        return np.stack([positive @ lo+negative @ hi-error,
                         positive @ hi+negative @ lo+error]).reshape(2, -1, 3, 3)

    def panel(a, b):
        high, min_up, max_up = upper(a, b)
        neg, min_neg, max_neg = negative(a, b)
        # Integrate both from the first knot and backward from the second.
        lo = np.maximum(p[0]-dp[0]-max_neg, p[1]-dp[1]-plus+min_up)
        hi = np.minimum(p[0]+dp[0]+max_up, p[1]+dp[1]+minus-min_neg)
        # Every P2 vertex shape integrates to zero, every edge shape
        # averages to 1/3. This avoids independent spatial worst cases.
        return spatial(lo, hi, gap), spatial(-neg, high, 0.), max(0., lo[3:].mean()-gap)
    return panel
