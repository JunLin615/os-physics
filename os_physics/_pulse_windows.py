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


def _dual_upper(panels, shape):
    """Mass and centroid dual for a piecewise linear upper envelope."""
    a, b, ceiling = shape
    width = b-a
    top = max(max(u, v) for x, y, u, v in panels)
    scale = top-min(min(u, v) for x, y, u, v in panels)
    if not scale:
        return top

    # Find a useful affine line on dimensionless coordinates. For fixed
    # slope, choose an intercept leaving unit mass above the line. Raising
    # the slope favours earlier times. Ties or a clipped search can only
    # spoil optimality: no floating calculation is used to certify the line.
    rows = [(float(x/width), float(y/width), float((u-top)/scale),
             float((v-top)/scale)) for x, y, u, v in panels]
    target = float(1/(ceiling*width))
    low, high = -8., 8.
    for _ in range(20):
        slope = (low+high)/2
        edges = [(x, y, u-slope*x, v-slope*y) for x, y, u, v in rows]
        left = min(min(u, v) for x, y, u, v in edges)
        right = max(max(u, v) for x, y, u, v in edges)
        for _ in range(24):
            level = (left+right)/2
            mass = moment = 0.
            for x, y, u, v in edges:
                if u <= level and v <= level:
                    continue
                if u <= level:
                    x += (y-x)*(level-u)/(v-u)
                elif v <= level:
                    y -= (y-x)*(level-v)/(u-v)
                mass += y-x
                moment += (y-x)*(x+y)/2
            if mass > target:
                left = level
            else:
                right = level
        if moment > 0:
            low = slope
        else:
            high = slope

    # Integral of (u + (v-u)t)_+ over [0,1] is a trapezoid or a triangle.
    alpha, beta = top+scale*Q(level), scale*Q(slope)/width
    bound = alpha
    for x, y, u, v in panels:
        lo, hi = sorted((u-alpha-beta*x, v-alpha-beta*y))
        if hi > 0:
            area = (hi+lo)/2 if lo >= 0 else hi**2/(2*(hi-lo))
            bound += ceiling*(y-x)*area
    return bound


def _range(terms, shape, *, centroid=False):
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
        return (value(a), value(a)) if centroid else value(a)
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
    upper, negative = [], []
    for (x, left), (y, right) in zip(nodes, nodes[1:]):
        pad = curvature*(y-x)**2/8
        if centroid:
            upper.append((x, y, left[1]+pad, right[1]+pad))
            negative.append((x, y, pad-left[0], pad-right[0]))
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

    old = fill(0), fill(1)
    if not centroid:
        return old
    return old, (-_dual_upper(negative, shape), _dual_upper(upper, shape))


def _budget(rows, index, gate):
    if not rows or "residual_power_upper_W" not in rows[index]:
        return Q()
    old = Q(rows[index-1]["end_error_upper_J"]) if index else Q()
    row = rows[index]
    start, stop = gate
    # Loss can only reduce the propagated error envelope.
    ramp = (stop-start)*(old+Q(row["residual_power_upper_W"])*(start+stop)/2)
    return min(ramp, Q(row["integral_error_upper_J_s"]))


def _adjoint(capacity, initial, segments, groups, gates, gains, *, reuse=True, counts=None, envelope=None):
    """Prefix radii for a common temperature driving all trial residuals."""
    from ._mode_residual import _dual, _factor, _root
    from ._pulse_envelope import panels

    active = [(k, w) for k, w in groups.items() if any(w)]
    if not active:
        if envelope is not None:
            envelope.extend([Q()]*len(segments))
        return [Q()]*len(segments)

    def dot(a, b):
        return sum(_number(x)*_number(y) for x, y in zip(a, b, strict=True))

    factor = _factor(capacity, len(initial), strict=True)
    size = _root(sum(_number(t)*dot(row, initial) for t, row in zip(initial, capacity, strict=True)))

    def grid(duration, gate):
        return sorted(set(gate) | {duration*j/16 for j in range(17)})

    sizes = []
    bounds = []
    current = size
    for segment, gate in zip(segments, gates, strict=True):
        if envelope is not None:
            nodes = grid(_number(segment["duration_s"]), gate)
            values, current = panels(capacity, factor, current, segment, nodes)
            bounds.append(values)
        size += sum(_dual(factor, tuple(map(_number, q))) for q in segment["impulses_J"])
        sizes.append(size)

    # These caches belong to this projection only. Capacity and active
    # weights are fixed. Histories of heat inputs affect sizes, which must
    # be applied *after* reusing the unit-temperature response.
    limit = 128 if reuse else 0

    @lru_cache(maxsize=limit)
    def prepare(key):
        duration, (start, stop), gain, K, rates = key
        nodes = grid(duration, (start, stop))
        kernels = []
        for k, (_, weights) in zip(rates, active, strict=True):
            row = [dot(weights, v)-k*dot(weights, c)
                   for v, c in zip(zip(*K), zip(*capacity), strict=True)]
            multipliers = []
            for t in nodes:
                tail = _exponential(k*(duration-t))
                local = _mul(_exponential(k*max(0, start-t)),
                             _primitive(k, stop-max(t, start)))
                multipliers.append((tail, _mul(_point(gain), local)))
            kernels.append((row, _dual(factor, row), multipliers))
        return nodes, kernels

    @lru_cache(maxsize=limit)
    def propagate(key, future):
        nodes, kernels = prepare(key)
        fields = []
        for value, (row, norm, multipliers) in zip(future, kernels, strict=True):
            values = [_add(_mul(value, tail), local) for tail, local in multipliers]
            fields.append((row, norm, values))

        # Between gate edges every weight is affine in exp(k*t)
        # (linear in t at k=0). Its range follows from both ends.
        units = []
        for p, (a, b) in enumerate(zip(nodes, nodes[1:])):
            center = [Q()]*len(initial)
            spread = Q()
            for row, norm, values in fields:
                lo = min(values[p][0], values[p+1][0])
                hi = max(values[p][1], values[p+1][1])
                center = [x+(lo+hi)*y/2 for x, y in zip(center, row, strict=True)]
                spread += norm*(hi-lo)/2
            units.append((b-a)*(_dual(factor, center)+spread))
        return tuple(values[0] for _, _, values in fields), units

    keys = [(_number(s["duration_s"]), tuple(gates[i]), gains[i],
             tuple(tuple(map(_number, row)) for row in s["conductance_W_K"]),
             tuple(rates[i] for rates, _ in active))
            for i, s in enumerate(segments)]
    budgets = []
    for end in range(len(segments)):
        # A zero terminal gain leaves this prefix unchanged. Keep the
        # segment in the backward sweep for every subsequent nonzero gate.
        if reuse and not gains[end]:
            budgets.append(budgets[-1] if budgets else Q())
            if envelope is not None:
                envelope.append(envelope[-1] if envelope else Q())
            continue
        total = refined = Q()
        future = (_point(Q()),)*len(active)
        for i in range(end, -1, -1):
            future, units = propagate(keys[i], future)
            total += sizes[i]*sum(units)
            if envelope is not None:
                refined += sum(x*y for x, y in zip(bounds[i], units, strict=True))
        if envelope is not None:
            envelope.append(refined)
        budgets.append(total)
    if counts is not None:
        counts.update(prepared=prepare.cache_info().misses, propagated=propagate.cache_info().misses,
                      hits=propagate.cache_info().hits)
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
    envelope = []
    adjoint = _adjoint(capacity, initial, segments, groups, parsed, gains, envelope=envelope)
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
        panel, dual = _range(terms, shape, centroid=True)
        lo, hi = _add(panel, (-radius, radius))
        old = max(lo, independent[0]), min(hi, independent[1])
        uniform = max(old[0], dual[0]-radius), min(old[1], dual[1]+radius)
        radius = min(radius, envelope[i])
        joint = (max(uniform[0], panel[0]-radius, dual[0]-radius),
                 min(uniform[1], panel[1]+radius, dual[1]+radius))
        if joint[0] > joint[1]:
            raise ArithmeticError("inconsistent partial window ranges")
        output[i]["window_J_s"] = dict(joint=list(_outward(joint)), separate=list(_outward(independent)),
                                       panel_joint=list(_outward(old)),
                                       uniform_joint=list(_outward(uniform)),
                                       envelope_upper=_outward((0, envelope[i]))[1],
                                       grouped_upper=_outward((0, grouped))[1],
                                       adjoint_upper=_outward((0, adjoint[i]))[1],
                                       residual_upper=_outward((0, radius))[1])
    return terms, shape, radius
