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


def _adjoint(capacity, initial, segments, groups, gates, gains):
    """Prefix radii for a common temperature driving all trial residuals."""
    from ._mode_residual import _dual, _factor, _root

    active = [(k, w) for k, w in groups.items() if any(w)]
    if not active:
        return [Q()]*len(segments)

    def dot(a, b):
        return sum(_number(x)*_number(y) for x, y in zip(a, b, strict=True))

    factor = _factor(capacity, len(initial), strict=True)
    size = _root(sum(_number(t)*dot(row, initial) for t, row in zip(initial, capacity, strict=True)))
    sizes = []
    for segment in segments:
        size += sum(_dual(factor, tuple(map(_number, q))) for q in segment["impulses_J"])
        sizes.append(size)

    budgets = []
    for end in range(len(segments)):
        total = Q()
        future = [_point(Q())]*len(active)
        for i in range(end, -1, -1):
            duration = _number(segments[i]["duration_s"])
            start, stop = gates[i]
            nodes = sorted({start, stop} | {duration*j/16 for j in range(17)})
            K = segments[i]["conductance_W_K"]
            kernels = []
            for j, (rates, weights) in enumerate(active):
                k = rates[i]
                row = [dot(weights, v)-k*dot(weights, c)
                       for v, c in zip(zip(*K), zip(*capacity), strict=True)]
                values = []
                for t in nodes:
                    tail = _mul(future[j], _exponential(k*(duration-t)))
                    local = _mul(_exponential(k*max(0, start-t)),
                                 _primitive(k, stop-max(t, start)))
                    values.append(_add(tail, _mul(_point(gains[i]), local)))
                future[j] = values[0]
                kernels.append((row, _dual(factor, row), values))

            # Between gate edges every weight is affine in exp(k*t)
            # (linear in t at k=0). Its range follows from both ends.
            for p, (a, b) in enumerate(zip(nodes, nodes[1:])):
                center = [Q()]*len(initial)
                spread = Q()
                for row, norm, values in kernels:
                    lo = min(values[p][0], values[p+1][0])
                    hi = max(values[p][1], values[p+1][1])
                    center = [x+(lo+hi)*y/2 for x, y in zip(center, row, strict=True)]
                    spread += norm*(hi-lo)/2
                total += (b-a)*sizes[i]*(_dual(factor, center)+spread)
        budgets.append(total)
    return budgets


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

    # Retain the earlier grouped bound as a second independent check.
    combined = [mode_history(capacity, initial, segments,
                             dict(weights=w, rates_per_s=k, shared_history=True))
                for k, w in groups.items() if any(w)]
    gains = list(map(_number, spec.get("window_gains", [1]*len(segments))))
    adjoint = _adjoint(capacity, initial, segments, groups, parsed, gains)
    terms = []
    independent = _point(Q())
    grouped = Q()
    for i, (segment, gate, gain) in enumerate(zip(segments, parsed, gains, strict=True)):
        for (weights, rates, states), rows in zip(modes, controls, strict=True):
            parts = _kernel(states[i], segment, weights, rates[i], gate, shape[1])
            terms.extend((_mul(c, _point(gain)), k, cut) for c, k, cut in parts)
            error = _budget(rows, i, gate)
            box = _add(_range(parts, shape), (-error, error))
            independent = _add(independent, _mul(box, _point(gain)))
        grouped += abs(gain)*sum(_budget(rows, i, gate) for rows in combined)
        radius = min(grouped, adjoint[i])
        lo, hi = _add(_range(terms, shape), (-radius, radius))
        joint = max(lo, independent[0]), min(hi, independent[1])
        if joint[0] > joint[1]:
            raise ArithmeticError("inconsistent partial window ranges")
        output[i]["window_J_s"] = dict(joint=list(_outward(joint)), separate=list(_outward(independent)),
                                       grouped_upper=_outward((0, grouped))[1],
                                       adjoint_upper=_outward((0, adjoint[i]))[1],
                                       residual_upper=_outward((0, radius))[1])
