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


def _ceiling(start, end, speed, arrival, h, acceleration):
    """Bound position using two launch parabolas and a connecting upper arc."""
    j = h*h*acceleration
    u, v = h*speed, h*arrival
    # Aim for continuous slopes at the two switches. For incompatible
    # endpoint extrema, any clipped subinterval still gives an upper arc.
    length = .5*(1.-np.divide(v-u, j, out=np.zeros_like(j), where=j > 0.))
    length = np.where((length > 0.) & (length <= 1.), length, .5)
    offset = end-start-.5*(u+v)
    center = .5+np.divide(offset, 2*j*length, out=np.zeros_like(j), where=j*length > 0.)
    left = np.clip(center-.5*length, 0., 1.-length)
    right = left+length

    def launch(t):
        return start+t*(u+.5*j*t)

    def return_path(t):
        return end+(t-1.)*(v+.5*j*(t-1.))

    # Use local coordinates on the arc. It has second derivative -j.
    a, b = launch(left), return_path(right)
    bow = .5*j*length**2
    vertex = .5+np.divide(b-a, 2*bow, out=np.zeros_like(j), where=bow > 0.)

    def maximum(first, last):
        # Both exterior pieces are convex. The inner maximum is at its
        # stationary point or one of its clipped endpoints.
        lo, hi = np.clip((np.array([[first], [last]])-left)/length, 0., 1.)
        x = np.clip(vertex, lo, hi)
        middle = np.maximum.reduce([(1-r)*a+r*b+r*(1-r)*bow for r in (lo, hi, x)])
        front = np.maximum(launch(first), launch(np.minimum(last, left)))
        back = np.maximum(return_path(last), return_path(np.maximum(first, right)))
        return np.maximum.reduce([np.where(first <= left, front, -np.inf),
                                  np.where(last >= right, back, -np.inf),
                                  np.where((last >= left) & (first <= right), middle, -np.inf)])
    return maximum


def envelopes(h, p, v, dp, dv, acceleration, shapes, gap, windows=None, positions=None, parabolic=False):
    """Return a panel evaluator after checking each node on this interval."""
    if windows is None:
        if np.any(abs(v[1]-v[0]) > acceleration*h+dv[0]+dv[1]):
            raise ValueError("velocity bands incompatible with acceleration limit")
        plus = _roof(*(v+dv), acceleration*h, h)[0]
        minus = _roof(*(-v+dv), acceleration*h, h)[0]
        difference = p[1]-p[0]
        if np.any((difference > plus+dp.sum(axis=0)) | (-difference > minus+dp.sum(axis=0))):
            raise ValueError("position bands incompatible with integrated velocity limits")
        windows = np.stack((v-dv, v+dv), axis=-1)
    if positions is None:
        positions = np.stack((p-dp, p+dp), axis=-1)
    return from_windows(h, acceleration, shapes, gap, windows, positions, parabolic)


def from_windows(h, acceleration, shapes, gap, windows, positions, parabolic=False):
    """Velocity and position bands already projected with the joint reach solver."""
    low, high_v = windows[..., 0], windows[..., 1]
    lower, upper_p = positions[..., 0], positions[..., 1]
    plus, upper = _roof(*high_v, acceleration*h, h)
    minus, negative = _roof(*(-low), acceleration*h, h)
    if parabolic:
        above = _ceiling(*upper_p, high_v[0], low[1], h, acceleration)
        below = _ceiling(*(-lower), -low[0], -high_v[1], h, acceleration)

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
        if parabolic:
            lo = np.maximum(lo, -below(a, b))
            hi = np.minimum(hi, above(a, b))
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
