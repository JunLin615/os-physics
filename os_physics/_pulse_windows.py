"""Partial exposure of a shared thermal pulse, in rational seconds."""
from functools import lru_cache
from fractions import Fraction as Q

from ._shared_pulse import _add, _fields, _mul, _point
from .pulse_reference import _decay, _number, _outward, mode_history, mode_reference


@lru_cache(maxsize=256)
def _primitive(rate, age):
    if age <= 0:
        return _point(Q())
    if not rate:
        return _point(age)
    return tuple((1-x)/rate for x in reversed(_decay(rate*age)))


def _kernel(previous, segment, weights, rate, gate, right):
    """List of (interval coefficient, decay rate, cutoff or None).

    None denotes exp(k*(x-right)), otherwise use the causal primitive
    at cutoff-x. Both have known curvature away from the cutoffs.
    """
    start, stop = gate
    decay = _decay(rate*start)
    width = _mul(decay, _primitive(rate, stop-start))
    terms = [(_mul(c, width), k, None) for k, c in previous.items()]
    for m, q in zip(segment["offsets_s"], segment["impulses_J"], strict=True):
        energy = sum(w*_number(x) for w, x in zip(weights, q, strict=True))
        for edge, sign in ((stop, 1), (start, -1)):
            age = edge-_number(m)
            if segment.get("support_s") is None:
                terms.append((_mul(_point(sign*energy), _primitive(rate, age)), 0, None))
            else:
                terms.append((_point(sign*energy), rate, age))
    return terms


@lru_cache(maxsize=256)
def _exponential(x):
    return _decay(x)


def _range(terms, shape):
    a, b, ceiling = shape
    grouped = {}
    for c, k, cut in terms:
        grouped[k, cut] = _add(grouped.get((k, cut), _point(Q())), c)
    terms = [(c, k, cut) for (k, cut), c in grouped.items() if any(c)]

    def value(x):
        result = _point(Q())
        for c, k, cut in terms:
            y = _exponential(k*(b-x)) if cut is None else _primitive(k, cut-x)
            result = _add(result, _mul(c, y))
        return result

    if a == b:
        return value(a)
    cuts = {a+(b-a)*i/32 for i in range(33)}
    curvature = Q()
    for c, k, cut in terms:
        if cut is not None and a < cut < b:
            cuts.add(cut)
        curvature += max(map(abs, c))*(k*k if cut is None else k)

    # The relative density has mean zero. Removing any linear slope
    # leaves its expectation unchanged. Use the midpoint secant.
    slope = (sum(value(b))-sum(value(a)))/(2*(b-a))
    nodes = [(x, _add(value(x), _point(-slope*x))) for x in sorted(cuts)]
    panels = []
    for (x, left), (y, right) in zip(nodes, nodes[1:]):
        pad = curvature*(y-x)**2/8
        panels.append((min(left[0], right[0])-pad, max(left[1], right[1])+pad, (y-x)*ceiling))

    def fill(i):
        total, remaining = Q(), Q(1)
        for panel in sorted(panels, key=lambda p: p[i], reverse=bool(i)):
            mass = min(remaining, panel[2])
            total += mass*panel[i]
            remaining -= mass
            if not remaining:
                return total
        raise ValueError("insufficient pulse support")

    return fill(0), fill(1)


def _budget(rows, index, gate):
    if not rows or "residual_power_upper_W" not in rows[index]:
        return Q()
    old = Q(rows[index-1]["end_error_upper_J"]) if index else Q()
    row = rows[index]
    start, stop = gate
    # Loss can only reduce the propagated error envelope.
    ramp = (stop-start)*(old+Q(row["residual_power_upper_W"])*(start+stop)/2)
    return min(ramp, Q(row["integral_error_upper_J_s"]))


def exposures(capacity, initial, segments, spec, controls, output):
    gates = spec["windows_s"]
    if not isinstance(gates, list) or len(gates) != len(segments):
        raise ValueError("one window per segment required")
    parsed = []
    for pair, segment in zip(gates, segments, strict=True):
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError("expected [start, stop] in seconds")
        a, b = map(_number, pair)
        if not 0 <= a < b <= _number(segment["duration_s"]):
            raise ValueError("window outside segment or empty")
        parsed.append((a, b))

    groups = {}
    modes = []
    shape = (Q(), Q(), Q())
    for term in spec["terms"]:
        weights = tuple(map(_number, term["weights"]))
        if "rates_per_s" in term:
            rates = tuple(map(_number, term["rates_per_s"]))
            old = groups.get(rates, [Q()]*len(weights))
            groups[rates] = [x+y for x, y in zip(old, weights, strict=True)]
        else:
            rates = tuple(mode_reference(capacity, s["conductance_W_K"], initial, s["duration_s"],
                                         [], [], [], [], weights=weights)["rate_per_s"] for s in segments)
        fields = list(_fields(capacity, initial, segments, weights, rates))
        shape = fields[-1][2] or shape
        energy = sum(w*_number(c)*_number(t) for w, row in zip(weights, capacity, strict=True)
                     for c, t in zip(row, initial, strict=True))
        states = [{0: _point(energy)}]+[end for end, _, _ in fields[:-1]]
        modes.append((weights, rates, states))

    # The same temperature drives all residuals. Only identical trial
    # propagators permit adding their rows before taking the dual norm.
    combined = [mode_history(capacity, initial, segments,
                             dict(weights=w, rates_per_s=k, shared_history=True))
                for k, w in groups.items() if any(w)]
    gains = spec.get("window_gains", [1]*len(segments))
    terms = []
    independent = _point(Q())
    radius = Q()
    for i, (segment, gate, gain) in enumerate(zip(segments, parsed, map(_number, gains), strict=True)):
        for (weights, rates, states), rows in zip(modes, controls, strict=True):
            parts = _kernel(states[i], segment, weights, rates[i], gate, shape[1])
            terms.extend((_mul(c, _point(gain)), k, cut) for c, k, cut in parts)
            error = _budget(rows, i, gate)
            box = _add(_range(parts, shape), (-error, error))
            independent = _add(independent, _mul(box, _point(gain)))
        radius += abs(gain)*sum(_budget(rows, i, gate) for rows in combined)
        lo, hi = _add(_range(terms, shape), (-radius, radius))
        joint = max(lo, independent[0]), min(hi, independent[1])
        if joint[0] > joint[1]:
            raise ArithmeticError("inconsistent partial window ranges")
        output[i]["window_J_s"] = dict(joint=list(_outward(joint)), separate=list(_outward(independent)),
                                       residual_upper=_outward((0, radius))[1])
