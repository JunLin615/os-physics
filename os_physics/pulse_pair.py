"""Cold passive pair with unequal capacities and unequal bath decay rates."""
from fractions import Fraction as Q

from .pulse_reference import _decay, _number, _outward, _single_rate


def asymmetric_pair(capacity_J_K, bath_W_K, link_W_K, duration_s, offsets_s,
                    impulses_J, support_s, max_rate_per_s, *, shared=False):
    """Enclose the end temperature difference T1−T2 for bounded positive pulses."""
    c, d = map(_number, capacity_J_K)
    b, e = map(_number, bath_W_K)
    h, t = map(_number, (link_W_K, duration_s))
    if min(c, d, t) <= 0 or min(b, e, h) < 0 or type(shared) is not bool:
        raise ValueError("positive capacities and time, passive conductances and boolean shared required")
    p, q = b/c, e/d
    k = (p*d+q*c)/(c+d)+h*(1/c+1/d)
    gamma = (q-p)/(c+d)
    records = []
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
    return dict(uncorrected_K=_outward(base), correction_K=_outward(correction),
                end_difference_K=_outward([x+y for x, y in zip(base, correction)]))


def _kernel(k, loss, age):
    """Mean exponential along the line between the two rates."""
    a, b = sorted((age*k, age*loss))
    if a == b:
        return _decay(a)
    x, y = _decay(a), _decay(b)
    return max(y[0], (x[0]-y[1])/(b-a)), min(x[1], (x[1]-y[0])/(b-a))
