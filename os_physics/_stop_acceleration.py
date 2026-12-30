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


def envelopes(h, p, v, dp, dv, acceleration, shapes, gap, windows=None, positions=None):
    """Return a panel evaluator after checking each node on this interval."""
    if windows is not None and positions is not None:
        return from_windows(h, acceleration, shapes, gap, windows, positions)
    jump = acceleration*h
    if windows is None:
        if np.any(abs(v[1]-v[0]) > jump+dv[0]+dv[1]):
            raise ValueError("velocity bands incompatible with acceleration limit")
        low, high = v-dv, v+dv
    else:
        low, high = windows[:, :, 0], windows[:, :, 1]
    plus, upper = _roof(*high, jump, h)
    minus, negative = _roof(*(-low), jump, h)
    difference = p[1]-p[0]
    if windows is None and np.any((difference > plus+dp.sum(axis=0)) | (-difference > minus+dp.sum(axis=0))):
        raise ValueError("position bands incompatible with integrated velocity limits")

    lower, upper_p = (p-dp, p+dp) if positions is None else (positions[..., 0], positions[..., 1])
    return _panel_bounds(shapes, gap, lower, upper_p, plus, upper, minus, negative)


def from_windows(h, acceleration, shapes, gap, windows, positions):
    """Velocity and position bands already projected with the joint reach solver."""
    plus, upper = _roof(*windows[..., 1], acceleration*h, h)
    minus, negative = _roof(*(-windows[..., 0]), acceleration*h, h)
    return _panel_bounds(shapes, gap, positions[..., 0], positions[..., 1], plus, upper, minus, negative)


def _panel_bounds(shapes, gap, lower, upper_p, plus, upper, minus, negative):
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
        lo = np.maximum(lower[0]-max_neg, lower[1]-plus+min_up)
        hi = np.minimum(upper_p[0]+max_up, upper_p[1]+minus-min_neg)
        # Every P2 vertex shape integrates to zero, every edge shape
        # averages to 1/3. This avoids independent spatial worst cases.
        return spatial(lo, hi, gap), spatial(-neg, high, 0.), max(0., lo[3:].mean()-gap)
    return panel


def _min_velocity(mean, other, jump):
    """Minimum endpoint velocity attaining a mean at least mean, other end ≤ other."""
    from fractions import Fraction
    from math import isqrt

    if mean > other+jump/2:
        raise ValueError("incompatible common knot velocity")
    if mean <= other-jump/2:
        return mean-jump/2
    # On the curved branch of the integrated roof, invert
    # mean = other + jump/2 - (other+jump-velocity)^2/(4*jump).
    # Round the root upward on a dyadic grid with at least 64 bits.
    square = 4*jump*(other+jump/2-mean)
    shift = max(0, 65+(square.denominator.bit_length()-square.numerator.bit_length())//2)
    numerator = square.numerator << (2*shift)
    root = isqrt(numerator//square.denominator)
    if root*root*square.denominator < numerator:
        root += 1
    return other+jump-Fraction(root, 1 << shift)


def knot_velocity(t, p, v, dp, dv, acceleration):
    """Forward/backward outer projection of the common nodal velocities."""
    from fractions import Fraction as Q
    from math import inf, nextafter

    def down(value):
        rounded = float(value)
        return nextafter(rounded, -inf) if Q(rounded) > value else rounded

    windows = np.empty((*p.shape, 2))
    for node in range(p.shape[1]):
        low = [Q(value)-Q(error) for value, error in zip(v[:, node], dv[:, node])]
        high = [Q(value)+Q(error) for value, error in zip(v[:, node], dv[:, node])]
        for forward in (True, False):
            sweep = range(len(t)-1) if forward else range(len(t)-2, -1, -1)
            for i in sweep:
                source, target = (i, i+1) if forward else (i+1, i)
                h = Q(t[i+1])-Q(t[i])
                jump = Q(acceleration[i, node])*h
                step = Q(p[i+1, node])-Q(p[i, node])
                spread = Q(dp[i, node])+Q(dp[i+1, node])
                # The velocity integral is symmetric in its two endpoint
                # velocities. The displacement always uses chronological order.
                left = _min_velocity((step-spread)/h, high[source], jump)
                right = -_min_velocity((-step-spread)/h, -low[source], jump)
                low[target] = max(low[target], low[source]-jump, left)
                high[target] = min(high[target], high[source]+jump, right)
                if low[target] > high[target]:
                    raise ValueError(f"incompatible common knot velocity at node {node}, knot {target}")
        windows[:, node] = [[down(a), -down(-b)] for a, b in zip(low, high)]
    return windows
