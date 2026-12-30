"""Cold passive pair with unequal capacities and unequal bath decay rates."""
from fractions import Fraction as Q

from .pulse_reference import _decay, _number, _outward, _single_rate


def asymmetric_pair(capacity_J_K, bath_W_K, link_W_K, duration_s, offsets_s,
                    impulses_J, support_s, max_rate_per_s, *, shared=False, exposure_s=None,
                    reference_s=None):
    """Enclose the end temperature difference T1−T2 for bounded positive pulses."""
    c, d = map(_number, capacity_J_K)
    b, e = map(_number, bath_W_K)
    h, t = map(_number, (link_W_K, duration_s))
    if min(c, d, t) <= 0 or min(b, e, h) < 0 or type(shared) is not bool:
        raise ValueError("positive capacities and time, passive conductances and boolean shared required")
    p, q = b/c, e/d
    k = (p*d+q*c)/(c+d)+h*(1/c+1/d)
    gamma = (q-p)/(c+d)
    records, pulses = [], []
    shape = None
    low = high = Q()
    for m, energy, span, r in zip(offsets_s, impulses_J, support_s, max_rate_per_s, strict=True):
        x, y = map(_number, energy)
        m, r = map(_number, (m, r))
        a, z = map(_number, span)
        if min(x, y) < 0 or not 0 <= a <= m <= z <= t:
            raise ValueError("nonnegative heat and valid support required")
        relative = a-m, z-m, r
        if shared and shape is not None and relative != shape:
            raise ValueError("shared pulses need matching relative supports and ceilings")
        shape = relative
        pulses.append((m, (a, z), r, x, y))
        records.append((m, (a, z), r, x/c-y/d))
        # Storage from a unit impulse is bracketed by the slowest and
        # fastest bath decays. Convolve with exp(-k age), then use the
        # known mean age and monotonicity of the age-normalized kernel.
        if gamma:
            factor = (x+y)*(t-m)
            low += factor*_kernel(k, max(p, q), t-a)[0]
            high += factor*_kernel(k, min(p, q), t-z)[1]
    if not records:
        raise ValueError("at least one pulse required")
    ref, _ = _single_rate(Q(1), k, t, records, shared)
    correction = sorted([gamma*low, gamma*high])
    base = ref["minimum"][0], ref["maximum"][1]
    storage = _outward([x+y for x, y in zip(base, correction)])
    combined = _modal_bounds(c, d, p, q, h, t, pulses, shared, storage) if gamma else storage
    result = dict(uncorrected_K=_outward(base), correction_K=_outward(correction),
                  end_difference_K=storage, modal_difference_K=combined)
    if reference_s is not None and exposure_s is None:
        raise ValueError("reference_s requires exposure_s")
    if exposure_s is not None:
        from ._shared_pulse import _mul

        if not isinstance(exposure_s, (list, tuple)) or len(exposure_s) != 2:
            raise ValueError("exposure_s needs start and stop after the segment")
        start, stop = map(_number, exposure_s)
        if not 0 <= start < stop:
            raise ValueError("exposure_s needs 0 <= start < stop")
        if not gamma:
            factor = _gate(k, start, stop)
            mean = _outward(_mul(base, factor))
            change = _outward(_mul(base, [x-1 for x in factor]))
        else:
            # Nonnegative states and non-increasing total stored heat.
            total = sum(x+y for _, _, _, x, y in pulses)
            energy = _outward((-total/d, total/c))
            mean = _modal_bounds(c, d, p, q, h, t, pulses, shared, energy, (start, stop))
            independent = _outward((Q(mean[0])-Q(combined[1]), Q(mean[1])-Q(combined[0])))
            change = _modal_bounds(c, d, p, q, h, t, pulses, shared, independent,
                                   (start, stop), subtract_end=True)
        result["exposure_difference_K"] = mean
        result["exposure_minus_end_K"] = change
        if reference_s is not None:
            if not isinstance(reference_s, (list, tuple)) or len(reference_s) != 2:
                raise ValueError("reference_s needs two times")
            a, b = map(_number, reference_s)
            if not 0 <= a < b:
                raise ValueError("reference_s needs 0 <= start < stop")
            if (a, b) == (start, stop):
                contrast = (0., 0.)
            elif not gamma:
                lo, hi = _gate(k, a, b)
                contrast = _outward(_mul(base, (factor[0]-hi, factor[1]-lo)))
            else:
                # Both averages are in the same energy interval.
                width = Q(energy[1])-Q(energy[0])
                contrast = _modal_bounds(c, d, p, q, h, t, pulses, shared,
                                         _outward((-width, width)), (start, stop),
                                         reference=(a, b))
            result["exposure_minus_reference_K"] = contrast
    return result


def _gate(rate, start, stop):
    """Mean of exp(-rate*s) over one source-free exposure."""
    from ._shared_pulse import _mul

    return _mul(_decay(rate*start), _kernel(rate, Q(), stop-start))


def _kernel(k, loss, age):
    """Mean exponential along the line between the two rates."""
    a, b = sorted((age*k, age*loss))
    if a == b:
        return _decay(a)
    x, y = _decay(a), _decay(b)
    return max(y[0], (x[0]-y[1])/(b-a)), min(x[1], (x[1]-y[0])/(b-a))


def _modal_bounds(c, d, p, q, h, t, pulses, shared, independent, exposure=None,
                  *, subtract_end=False, reference=None):
    """Use pointwise exponential envelopes to preserve a common waveform."""
    from math import isqrt
    from ._shared_pulse import _bounds, _mul, _point, _put

    a, b = p+h/c, q+h/d
    # Eigenvalues are (a+b ± gap)/2. All rates are nonnegative.
    square = (a-b)**2+4*h*h/(c*d)
    scale = 1 << 80
    floor = isqrt(int(square*scale**2))
    if not floor:
        return independent
    lo = Q(floor, scale)
    hi = lo+Q(lo*lo < square, scale)
    slow = max(Q(), (a+b-hi)/2), (a+b-lo)/2
    fast = (a+b+lo)/2, (a+b+hi)/2
    k = (p*d+q*c)/(c+d)+h*(1/c+1/d)
    groups = {}
    for i, (m, span, r, x, y) in enumerate(pulses):
        start, stop = span
        shape = start-m, stop-m, r
        field = groups.setdefault((None if shared else i, shape), {})
        value = x/c-y/d
        derivative = -k*value+(q-p)*(x+y)/(c+d)
        # A+B=value, -slow*A-fast*B=derivative.
        numerator = sorted(derivative+v*value for v in fast)
        coef = _mul(numerator, (1/hi, 1/lo))
        for rates, amplitude in ((slow, coef), (fast, (value-coef[1], value-coef[0]))):
            rate, upper = rates
            # Factor out exp(rate*(s-stop)). Bound the remaining positive
            # factor on the whole support before selecting either envelope.
            weight = (_decay(rate*(t-stop)+(upper-rate)*(t-start))[0],
                      _decay(rate*(t-stop))[1])
            if exposure is not None:
                # The mean decay decreases with rate for all s >= 0.
                # Subtract before integrating over uncertain pulse times.
                # A difference of two means need not be monotone in rate.
                low = high = int(subtract_end)
                if reference is not None:
                    low = _gate(upper, *reference)[0]
                    high = _gate(rate, *reference)[1]
                weight = _mul(weight, (_gate(upper, *exposure)[0]-high,
                                       _gate(rate, *exposure)[1]-low))
            _put(field, rate, _mul(amplitude, weight))

    limits = list(independent)
    for j in (0, 1):
        total = Q()
        for (_, shape), field in groups.items():
            envelope = {rate: _point(pair[j]) for rate, pair in field.items()}
            bound = _bounds(envelope, shape, (-float("inf"), float("inf")))
            total += Q(bound[j])
        limits[j] = (max if j == 0 else min)(limits[j], _outward((total, total))[j])
    if limits[0] > limits[1]:
        raise ArithmeticError("disjoint two-node enclosures")
    return tuple(limits)


def from_segment(capacity, initial, segments, spec):
    """Use the actual stored matrices after thermal_pulses input validation."""
    if not isinstance(spec, dict) or set(spec) not in (
            {"shared"}, {"shared", "exposure_s"}, {"shared", "exposure_s", "reference_s"}):
        raise ValueError("pair_reference requires a shared flag")
    if "reference_s" in spec and spec["reference_s"] is None:
        raise ValueError("reference_s needs two times")
    if "exposure_s" in spec and spec["exposure_s"] is None:
        raise ValueError("exposure_s needs two times")
    if len(initial) != 2 or any(initial) or len(segments) != 1:
        raise ValueError("pair_reference requires two initially cold nodes and one segment")
    s, = segments
    if s.get("support_s") is None or s.get("max_rate_per_s") is None:
        raise ValueError("pair_reference requires supports and finite rate ceilings")
    if capacity[0][1] or capacity[1][0]:
        raise ValueError("pair_reference requires diagonal capacity")
    (a, b), (c, d) = [list(map(_number, row)) for row in s["conductance_W_K"]]
    if b != c:
        raise ValueError("pair_reference requires exactly symmetric conductance")
    return asymmetric_pair([capacity[0][0], capacity[1][1]], [a+b, d+c], -b,
                           s["duration_s"], s["offsets_s"], s["impulses_J"],
                           s["support_s"], s["max_rate_per_s"], **spec)
