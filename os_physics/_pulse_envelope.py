"""C-norm bounds for passive thermal histories with shared pulse densities."""
from fractions import Fraction as Q
from functools import lru_cache

from ._mode_residual import _dual, _factor
from .pulse_reference import _decay, _number


@lru_cache(maxsize=32)
def _floor(capacity, conductance):
    """Certify K >= rate C in exact arithmetic. Inputs already SPD and PSD."""
    n = len(capacity)
    high = min(conductance[i][i]/capacity[i][i] for i in range(n))
    low = Q()
    for _ in range(12):
        if not high:
            break
        rate = (low+high)/2
        trial = [[k-rate*c for k, c in zip(v, w)] for v, w in zip(conductance, capacity)]
        try:
            _factor(trial, n, strict=False)
        except ValueError:
            high = rate
        else:
            low = rate
    return low


def _fraction(rate, pulse, left, right):
    """Upper bound on attenuated mass at any time in a closed panel."""
    m, a, b, ceiling = pulse
    if right < a:
        return Q()
    decay = _decay(rate*max(Q(), left-b))[1]
    if ceiling is None:
        return decay
    width = min(right, b)-a
    mass = min(Q(1), width*ceiling)
    if right < m:
        # A fraction p before right limits the mean to p*right+(1-p)*b.
        mass = min(mass, (b-m)/(b-right))
    if rate:
        mass = min(mass, ceiling*(1-_decay(rate*width)[0])/rate)
    return decay*mass


def panels(capacity, factor, size, segment, nodes):
    """Bound every panel and the endpoint from a common segment start."""
    def matrix(rows):
        return tuple(tuple(map(_number, row)) for row in rows)

    rate = _floor(matrix(capacity), matrix(segment["conductance_W_K"]))
    pulses = {}
    for j, (m, q) in enumerate(zip(segment["offsets_s"], segment["impulses_J"], strict=True)):
        m = _number(m)
        key = (m, m, m, None)
        if segment.get("support_s") is not None:
            a, b = map(_number, segment["support_s"][j])
            key = (m, a, b, _number(segment["max_rate_per_s"][j]))
        old = pulses.get(key, [Q()]*len(factor))
        pulses[key] = [x+_number(y) for x, y in zip(old, q, strict=True)]
    forcing = [(pulse, _dual(factor, q)) for pulse, q in pulses.items() if any(q)]

    def upper(a, b):
        total = size*_decay(rate*a)[1]
        total += sum(strength*_fraction(rate, pulse, a, b) for pulse, strength in forcing)
        # Round outward after each step to limit denominator growth.
        scale = 1 << 120
        return Q(-((-total*scale)//1), scale)

    return [upper(a, b) for a, b in zip(nodes, nodes[1:])], upper(nodes[-1], nodes[-1])
