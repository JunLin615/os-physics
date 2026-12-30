"""Signed exposures of bounded modal waveforms under one affine clock."""
from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from itertools import product

from .modal_gate_box import _exact
from .modal_reduction import waveform_range


def _primitive(wave, weight):
    """Integrate each signed parabolic envelope, including partial pieces."""
    times = list(map(_exact, wave["times_s"]))
    values = [sorted(weight*_exact(x) for x in pair) for pair in wave["samples_m"]]
    errors = [4*abs(weight)*_exact(e) for e in wave["interpolation_m"]]

    def area(j, u, side):
        a, b = values[j][side], values[j+1][side]
        e = errors[j] if side else -errors[j]
        return (times[j+1]-times[j])*u*(a+u*((b-a+e)/2-u*e/3))

    prefix = [[Q(), Q()]]
    for j in range(len(errors)):
        prefix.append([prefix[-1][i]+area(j, Q(1), i) for i in range(2)])

    def at(t):
        j = min(bisect_right(times, t)-1, len(errors)-1)
        u = (t-times[j])/(times[j+1]-times[j])
        return [prefix[j][i]+area(j, u, i) for i in range(2)]

    return at


def _section(wave, lo, hi):
    times = wave["times_s"]
    i = min(bisect_right(times, lo)-1, len(times)-2)
    j = max(i+1, bisect_left(times, hi))
    return dict(times_s=times[i:j+1], samples_m=wave["samples_m"][i:j+1],
                interpolation_m=wave["interpolation_m"][i:j])


def waveform_gates(waves, weights, windows_s, contrasts, *, rate=(1, 1), offset_s=(0, 0),
                   divisions=1):
    """Enclose linear combinations of means of one signed waveform sum.

    Supply scan_waveforms outputs and their gains, nonnegative label
    intervals and one row of gains per requested window contrast. Physical
    time = rate * label + offset_s. Split each clock axis into divisions
    equal parts. Return exact rational interval pairs in metres.
    """
    r, s = map(_exact, rate)
    d, e = map(_exact, offset_s)
    gates = [tuple(map(_exact, pair)) for pair in windows_s]
    if not (0 < r <= s and d <= e and gates and all(0 <= a < b for a, b in gates)):
        raise ValueError("ordered clock ranges, positive rate and positive windows required")
    if type(divisions) is not int or divisions < 1:
        raise ValueError("positive integer divisions required")
    waves, weights = list(waves), list(map(_exact, weights))
    contrasts = [tuple(map(_exact, row)) for row in contrasts]
    endpoints = sorted({t for pair in gates for t in pair})
    waveform_range(waves, weights, (r*endpoints[0]+d, s*endpoints[-1]+e))
    primitives = [_primitive(w, k) for w, k in zip(waves, weights, strict=True)]

    dr, dd = (s-r)/divisions, (e-d)/divisions
    cells = [_cell(waves, weights, gates, contrasts, endpoints, primitives,
                   r+i*dr, r+(i+1)*dr, d+j*dd, d+(j+1)*dd)
             for i, j in product(range(divisions), repeat=2)]
    return [(min(a for a, _ in col), max(b for _, b in col)) for col in zip(*cells)]


def _cell(waves, weights, gates, contrasts, endpoints, primitives, r, s, d, e):
    def span(lo, hi):
        sections = [_section(w, lo, hi) for w in waves]
        return waveform_range(sections, weights, (lo, hi))["range_m"]

    center, areas, rates = {}, {}, {}
    for t in endpoints:
        lo, hi = r*t+d, s*t+e
        center[t] = (lo+hi)/2
        areas[t] = tuple(map(sum, zip(*(f(center[t]) for f in primitives))))
        rates[t] = span(lo, hi)

    def contrast(row):
        pieces = []
        cuts = sorted({t for k, pair in zip(row, gates, strict=True) if k for t in pair})
        for a, b in zip(cuts, cuts[1:]):
            gain = sum(k/(y-x) for k, (x, y) in zip(row, gates, strict=True) if x <= a and b <= y)
            if not gain:
                continue
            # If the endpoints can pass each other across clock settings,
            # avoid subtracting uncertain strips divided by a tiny width.
            if s*a+e >= r*b+d:
                low, high = sorted(gain*(b-a)*v for v in span(r*a+d, s*b+e))
                pieces.append((low, high))
                continue
            pieces.append((a, b, gain))

        def upper(sign):
            base = area = Q()
            jumps = {}
            for piece in pieces:
                if len(piece) == 2:
                    base += sign*piece[sign > 0]
                    continue
                a, b, gain = piece
                k = sign*gain
                area += k*(areas[b][k > 0]-areas[a][k > 0])
                jumps[a] = jumps.get(a, 0)-k
                jumps[b] = jumps.get(b, 0)+k

            # Moving one cut transfers the integral of the SAME waveform
            # across it. Each transfer is bounded by its displacement times
            # either endpoint-strip extremum. The maximum of these affine
            # numerators divided by positive rate is bounded at corners.
            def bound(speed, shift):
                extra = sum(max(k*(speed*t+shift-center[t])*v for v in rates[t])
                            for t, k in jumps.items())
                return base+(area+extra)/speed

            return max(bound(*corner) for corner in product((r, s), (d, e)))

        return -upper(-1), upper(1)

    return [contrast(row) for row in contrasts]
