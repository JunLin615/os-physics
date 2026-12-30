"""One bounded relative density through switches of a scalar thermal mode."""
from fractions import Fraction as Q

from .pulse_reference import _decay, _number, _outward, mode_reference, scalar_pulse


def _add(a, b):
    return a[0]+b[0], a[1]+b[1]


def _mul(a, b):
    values = [x*y for x in a for y in b]
    return min(values), max(values)


def _point(x):
    return x, x


def _scale(field, factor):
    return {k: _mul(x, factor) for k, x in field.items()}


def _put(field, k, span):
    field[k] = _add(field.get(k, _point(Q())), span)


def _bounds(field, shape, independent):
    # The key zero holds all constant and fixed-mean contributions.
    constant = field.get(0, _point(Q()))
    if not shape or len(field) == 1:
        return list(_outward(constant))
    a, b, ceiling = shape
    center = edges = constant
    panels = 16
    curvature = [_point(Q())]*panels
    for rate, coeff in field.items():
        if not rate:
            continue
        control = scalar_pulse(1, rate, 1, b-a, (0, b-a), -a, ceiling)
        center = _add(center, _mul(coeff, control["center"]["end_K"]))
        edges = _add(edges, _mul(coeff, control["edges"]["end_K"]))
        # Keep opposite signs on the same subinterval to capture
        # cancellation. The exponential increases with offset.
        right = Q(1)
        for i in range(panels):
            left, upper = _decay(rate*(b-a)*(i+1)/panels)
            span = _mul(coeff, (rate**2*left, rate**2*right))
            curvature[i] = _add(curvature[i], span)
            right = upper

    def second(name):
        return ceiling*sum((v**3-u**3)/3 for u, v in control[name]["windows_s"])

    # For L <= f'' <= U, both f - L*x²/2 and U*x²/2 - f
    # are convex. Center and edges bracket their expectations.
    half = (second("edges")-second("center"))/2
    lo = min(x for x, _ in curvature)
    hi = max(y for _, y in curvature)
    lower = max(center[0]+min(0, lo)*half, edges[0]-max(0, hi)*half)
    upper = min(center[1]+max(0, hi)*half, edges[1]-min(0, lo)*half)
    x, y = _outward((lower, upper))
    return [max(x, independent[0]), min(y, independent[1])]


def _fields(capacity, initial, segments, weights, rates=None):
    """Represent the response by coefficients of exp(k*(x-b)), a<=x<=b."""
    def dot(row):
        return sum(v*_number(w) for v, w in zip(weights, row, strict=True))

    previous = {0: _point(sum(dot(col)*_number(x)
                              for col, x in zip(zip(*capacity), initial, strict=True)))}
    shape = None
    for index, segment in enumerate(segments):
        duration = _number(segment["duration_s"])
        rate = rates[index] if rates is not None else mode_reference(
            capacity, segment["conductance_W_K"], initial, duration,
            [], [], [], [], weights=weights)["rate_per_s"]

        def kernels(age):
            decay = _decay(rate*age)
            area = tuple((1-x)/rate for x in reversed(decay)) if rate else _point(age)
            return decay, area

        decay, integral = kernels(duration)
        end, area = _scale(previous, decay), _scale(previous, integral)
        timed = segment.get("support_s") is not None
        for j, (m, vector) in enumerate(zip(segment["offsets_s"], segment["impulses_J"], strict=True)):
            q, m = dot(vector), _number(m)
            if timed:
                a, b = (_number(x)-m for x in segment["support_s"][j])
                relative = a, b, _number(segment["max_rate_per_s"][j])
                if shape is not None and shape != relative:
                    raise ValueError("all segments need the same relative support and rate ceiling")
                shape = relative
            if not timed or not rate:
                decay, integral = kernels(duration-m)
                _put(end, 0, _mul(_point(q), decay))
                _put(area, 0, _mul(_point(q), integral))
            else:
                coeff = _mul(_point(q), _decay(rate*(duration-m-b)))
                _put(end, rate, coeff)
                _put(area, 0, _point(q/rate))
                _put(area, rate, _mul(_point(-1/rate), coeff))
        yield end, area, shape
        previous = end


def history(capacity, initial, segments, weights, independent):
    output = []
    fields = _fields(capacity, initial, segments, weights)
    for (end, area, shape), old in zip(fields, independent, strict=True):
        output.append(dict(end_range_J=_bounds(end, shape, old["end_range_J"]),
                           integral_range_J_s=_bounds(area, shape, old["integral_range_J_s"])))
    return output


def projection(capacity, initial, segments, spec, *, return_kernel=False):
    """Add signed modes and segment integrals before enclosing one common pulse."""
    from .pulse_reference import mode_history

    terms = spec["terms"]
    gains = spec.get("window_gains", [1]*len(segments))
    if (set(spec)-{"terms", "window_gains", "windows_s"} or not isinstance(terms, list) or not terms
            or not isinstance(gains, list) or len(gains) != len(segments)):
        raise ValueError("provide mode terms and optional gain per segment")
    controls = []
    fields = []
    for term in terms:
        if (not isinstance(term, dict) or "weights" not in term
                or set(term)-{"weights", "rates_per_s"}):
            raise ValueError("each term needs weights and optional trial rates")
        controls.append(mode_history(capacity, initial, segments, dict(term, shared_history=True)))
        rates = tuple(map(_number, term["rates_per_s"])) if "rates_per_s" in term else None
        fields.append(_fields(capacity, initial, segments, tuple(map(_number, term["weights"])), rates))

    def combine(target, field, gain):
        for k, span in field.items():
            _put(target, k, _mul(span, _point(gain)))

    def enclose(field, error, independent, shape):
        lo, hi = _bounds(field, shape, (-float("inf"), float("inf")))
        joint = _outward((Q(lo)-error, Q(hi)+error))
        lower, upper = max(joint[0], independent[0]), min(joint[1], independent[1])
        if lower > upper:
            raise ArithmeticError("inconsistent projected ranges")
        return dict(joint=list(_outward((lower, upper))), separate=list(_outward(independent)),
                    residual_upper=_outward((0, error))[1])

    window = {}
    separate = _point(Q())
    inherited = Q()
    output = []
    for gain, rows, kernels in zip(map(_number, gains), zip(*controls, strict=True),
                                    zip(*fields, strict=True), strict=True):
        end, area = {}, {}
        end_box = area_box = _point(Q())
        end_error = area_error = Q()
        for row, (value, integral, shape) in zip(rows, kernels, strict=True):
            combine(end, value, 1)
            combine(area, integral, 1)
            end_box = _add(end_box, tuple(map(Q, row["end_range_J"])))
            area_box = _add(area_box, tuple(map(Q, row["integral_range_J_s"])))
            end_error += Q(row.get("end_error_upper_J", 0))
            area_error += Q(row.get("integral_error_upper_J_s", 0))
        combine(window, area, gain)
        inherited += abs(gain)*area_error
        separate = _add(separate, _mul(area_box, _point(gain)))
        output.append(dict(end_J=enclose(end, end_error, end_box, shape),
                           integral_J_s=enclose(area, area_error, area_box, shape),
                           window_J_s=enclose(window, inherited, separate, shape)))
    if "windows_s" in spec:
        from ._pulse_windows import exposures
        kernel = exposures(capacity, initial, segments, spec, controls, output)
        if return_kernel:
            return output, kernel
    return output
