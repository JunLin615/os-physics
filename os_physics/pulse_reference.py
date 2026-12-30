"""Rational finite-pulse controls for an initially cold scalar thermal node."""
from fractions import Fraction as Q

from .elastic_roundoff import _number


def _decay(x):
    """Bracket exp(-x) for nonnegative rational x."""
    scale = 1 << 256
    if x >= 256:
        return Q(), Q(1,scale)  # e > 2
    squares = 0
    while 2*x > 1:
        x /= 2
        squares += 1
    term = upper = Q(1)
    for j in range(1, 51):
        term *= -x/j
        upper += term
    lower = upper-term
    # Odd/even alternating sums bracket the reduced exponential.
    # Round outward between squarings to limit denominator growth.
    for _ in range(squares):
        lower = Q((lower*lower*scale)//1,scale)
        upper = Q(-((-upper*upper*scale)//1),scale)
    return lower,upper


def scalar_pulse(capacity_J_K, conductance_W_K, energy_J, duration_s,
                 support_s, offset_s, max_rate_per_s):
    """Bracket endpoint and integrated temperature rise at both extremal pulses.

    The pulse has fixed total heat, time centroid, support and an upper
    bound on normalized density. Return fractions for the represented data.
    Each witness contains its actual powered windows and two bracketing pairs.
    """
    c,k,q,t,m,r = map(_number,(capacity_J_K,conductance_W_K,energy_J,
                               duration_s,offset_s,max_rate_per_s))
    a,b = map(_number,support_s)
    if c <= 0 or k < 0 or q < 0 or r <= 0 or not 0 <= a < b <= t:
        raise ValueError("expected positive capacity and rate, nonnegative heat and conductance, valid support")
    width = 1/r
    if not a+width/2 <= m <= b-width/2:
        raise ValueError("infeasible energy centroid or support")
    gap = b-a-width
    late = (m-a-width/2)/gap if gap else Q()

    def evaluate(windows):
        spans = tuple((u,v) for u,v in windows if u < v)
        if not k:
            end = (q/c,)*2
            integral = (q*(t-m)/c,)*2
        else:
            low = high = Q()
            for u,v in spans:
                left = _decay((t-u)*k/c)
                right = _decay((t-v)*k/c)
                low += right[0]-left[1]
                high += right[1]-left[0]
            end = max(Q(),low*q*r/k), min(q/c,high*q*r/k)
            integral = tuple((q-c*x)/k for x in reversed(end))
        return dict(windows_s=spans,end_K=end,integral_K_s=integral)

    return dict(center=evaluate([(m-width/2,m+width/2)]),
                edges=evaluate([(a,a+(1-late)*width),(b-late*width,b)]))


def outward_range(witnesses, field):
    """Return binary64 endpoints enclosing both witness brackets."""
    low = min(witnesses[key][field][0] for key in ("center","edges"))
    high = max(witnesses[key][field][1] for key in ("center","edges"))
    return _outward((low,high))


def _outward(span):
    import math

    low,high = span
    a,b = float(low),float(high)
    if Q(a) > low:
        a = math.nextafter(a,-math.inf)
    if Q(b) < high:
        b = math.nextafter(b,math.inf)
    if not math.isfinite(a) or not math.isfinite(b):
        raise OverflowError("endpoint exceeds finite binary64 range")
    return a,b


def diagonal_history(capacity, initial, segments):
    """Enclose marginal node readings after normal thermal_pulses validation.

    Timed inputs have independent schedules, with finite rate limits and
    supports. Instantaneous impulses have neither. Rational state intervals
    propagate between segments without converting through binary64.
    """
    def diagonal(matrix):
        if any(v for i,row in enumerate(matrix) for j,v in enumerate(row) if i != j):
            raise ValueError("diagonal reference requires exactly diagonal matrices")
        return [_number(row[i]) for i,row in enumerate(matrix)]

    def product(x,y):
        values = [a*b for a in x for b in y]
        return min(values),max(values)

    def add(x,y):
        return x[0]+y[0],x[1]+y[1]

    def free(c,k,duration):
        decay = _decay(k*duration/c)
        area = (duration,duration) if not k else tuple(c*(1-x)/k for x in reversed(decay))
        return decay,area

    heat = diagonal(capacity)
    states = [(_number(x),)*2 for x in initial]
    for segment in segments:
        dt = _number(segment["duration_s"])
        supports = segment.get("support_s")
        ceilings = segment.get("max_rate_per_s")
        if supports is not None and ceilings is None and len(supports):
            raise ValueError("diagonal reference needs a rate ceiling for each time support")
        exposure = []
        for i,(c,k) in enumerate(zip(heat,diagonal(segment["conductance_W_K"]),strict=True)):
            if c <= 0 or k < 0:
                raise ValueError("expected positive capacity and nonnegative conductance")
            decay,area = free(c,k,dt)
            end,integral = product(states[i],decay),product(states[i],area)
            for j,offset in enumerate(segment["offsets_s"]):
                q = _number(segment["impulses_J"][j][i])
                if not q:
                    continue
                m = _number(offset)
                if not 0 <= m <= dt:
                    raise ValueError("pulse outside the recorded segment")
                if supports is None:
                    decay,area = free(c,k,dt-m)
                    end = add(end,product((q/c,)*2,decay))
                    integral = add(integral,product((q/c,)*2,area))
                else:
                    w = scalar_pulse(c,k,abs(q),dt,supports[j],m,ceilings[j])
                    sign = (1,1) if q>0 else (-1,-1)
                    for_end = (w["center"]["end_K"][0],w["edges"]["end_K"][1])
                    for_area = (w["edges"]["integral_K_s"][0],w["center"]["integral_K_s"][1])
                    end = add(end,product(sign,for_end))
                    integral = add(integral,product(sign,for_area))
            states[i] = end
            exposure.append(integral)
        yield dict(end_range_K=[list(_outward(x)) for x in states],
                   integral_range_K_s=[list(_outward(x)) for x in exposure])


def pair_reference(capacity_J_K, bath_W_K, link_W_K, duration_s, offsets_s,
                   impulses_J, support_s, max_rate_per_s, *, shared=False):
    """Cold symmetric two-node network. Differences are first minus second.

    A common relative density is translated to each pulse centroid when
    shared=True. Otherwise the pulse densities are independent. Return
    rational brackets for each marginal extremum and directed float ranges.
    """
    c,b,h,t = map(_number,(capacity_J_K,bath_W_K,link_W_K,duration_s))
    if c <= 0 or min(b,h) < 0 or t <= 0 or type(shared) is not bool:
        raise ValueError("positive capacity and time, passive links and boolean shared required")
    records = []
    shape = None
    for m,q,span,r in zip(offsets_s,impulses_J,support_s,max_rate_per_s,strict=True):
        m,r = map(_number,(m,r))
        x,y = map(_number,q)
        a,d = map(_number,span)
        relative = a-m,d-m,r
        if shared and shape is not None and relative != shape:
            raise ValueError("shared pulses need identical relative supports and rate ceilings")
        shape = relative
        records.append((m,(a,d),r,x-y,x+y))
    if not records:
        raise ValueError("at least one pulse required")

    diff = [(m,span,r,q) for m,span,r,q,_ in records]
    total = [(m,span,r,q) for m,span,r,_,q in records]
    end,area = _single_rate(c,b+2*h,t,diff,shared)
    stored,_ = _single_rate(Q(1),b/c,t,total,shared)
    return dict(end_difference_K=end,integral_difference_K_s=area,stored_J=stored)


def _single_rate(c,k,t,records,shared,initial=Q()):
    # Merge coincident signed pulses only when their density is identical.
    grouped = {}
    for j,(m,span,r,q) in enumerate(records):
        key = (m,span,r,None if shared else j)
        grouped[key] = grouped.get(key,Q())+q
    pairs = []
    for (m,span,r,_),q in grouped.items():
        controls = scalar_pulse(c,k,abs(q),t,span,m,r)
        pairs.append((1 if q >= 0 else -1,controls))

    def extrema(field,base):
        groups = []
        for weight,controls in pairs:
            pair = [tuple(sorted(weight*v for v in controls[key][field]))
                    for key in ("center","edges")]
            if not shared or not groups:
                groups.append(pair)
            else:
                for i,row in enumerate(pair):
                    groups[0][i] = tuple(a+b for a,b in zip(groups[0][i],row))

        # Sum witnesses before ordering, even if their brackets overlap.
        def bound(op):
            return tuple(base[i]+sum(op(a[i],b[i]) for a,b in groups) for i in (0,1))
        low,high = bound(min),bound(max)
        return dict(minimum=low,maximum=high,outward=_outward((low[0],high[1])))

    end = sorted(initial*v for v in _decay(k*t/c))
    area = sorted(c*(initial-v)/k for v in end) if k else (initial*t,)*2
    return extrema("end_K",end),extrema("integral_K_s",area)


def mode_reference(capacity_J_K, conductance_W_K, initial_rise_K, duration_s,
                   offsets_s, impulses_J, support_s, max_rate_per_s, *,
                   weights, shared=False):
    """Exact single-rate control of aᵀ C T (J) with dimensionless a=weights.

    Check the left equation on the supplied matrices in rational arithmetic.
    This checks closure of the scalar observable only, not matrix passivity.
    """
    a = tuple(map(_number,weights))
    t = _number(duration_s)
    if not a or t <= 0 or type(shared) is not bool:
        raise ValueError("nonempty mode, positive duration and boolean shared required")

    def dot(x,y):
        return sum(v*_number(w) for v,w in zip(x,y,strict=True))

    def left(matrix):
        rows = tuple(matrix)
        if len(rows) != len(a) or any(len(row) != len(a) for row in rows):
            raise ValueError("square matrices must match weights")
        return tuple(dot(a,col) for col in zip(*rows))

    mass,loss = left(capacity_J_K),left(conductance_W_K)
    if not any(mass):
        raise ValueError("mode must have nonzero capacity row")
    rate = next(k/c for k,c in zip(loss,mass) if c)
    if rate < 0 or any(k != rate*c for k,c in zip(loss,mass)):
        raise ValueError("expected an exact nonnegative single decay rate")
    records = []
    shape = None
    for m,q,span,r in zip(offsets_s,impulses_J,support_s,max_rate_per_s,strict=True):
        m,r = map(_number,(m,r))
        x,y = map(_number,span)
        relative = x-m,y-m,r
        if shared and shape is not None and relative != shape:
            raise ValueError("shared pulses need identical relative supports and rate ceilings")
        shape = relative
        records.append((m,(x,y),r,dot(a,q)))
    end,area = _single_rate(Q(1),rate,t,records,shared,dot(mass,initial_rise_K))
    return dict(rate_per_s=rate,end_J=end,integral_J_s=area)


def mode_history(capacity, initial, segments, spec):
    """Propagate one energy mode after thermal_pulses validation.

    By default each segment has its own densities independent of prior segments.
    Positive scalar decay propagators preserve the ordering of initial energy.
    """
    if isinstance(spec, dict) and "terms" in spec:
        from ._shared_pulse import projection
        return projection(capacity, initial, segments, spec)
    if isinstance(spec, dict) and "rates_per_s" in spec:
        from ._mode_residual import history as residual_history
        return residual_history(capacity, initial, segments, spec)
    if isinstance(spec, dict) and "shared_history" in spec:
        from ._shared_pulse import history as shared_history
        if set(spec) != {"weights", "shared_history"} or spec["shared_history"] is not True:
            raise ValueError("use shared_history=true with weights alone")
        weights = tuple(map(_number, spec["weights"]))
        independent = mode_history(capacity, initial, segments, dict(weights=weights, shared=True))
        return shared_history(capacity, initial, segments, weights, independent)
    if not isinstance(spec,dict) or "weights" not in spec or set(spec)-{"weights","shared"}:
        raise ValueError("supply mode weights and optional shared flag")
    a = tuple(map(_number,spec["weights"]))
    shared = spec.get("shared",False)
    previous = None
    history = []
    for segment in segments:
        t = _number(segment["duration_s"])
        timed = segment.get("support_s") is not None
        offsets = segment["offsets_s"]
        energies = segment["impulses_J"]
        if timed and len(offsets) and segment.get("max_rate_per_s") is None:
            raise ValueError("mode reference requires finite pulse rate ceilings")
        control = mode_reference(capacity,segment["conductance_W_K"],initial,t,
                                 offsets if timed else [],energies if timed else [],
                                 segment["support_s"] if timed else [],
                                 segment.get("max_rate_per_s") if timed and len(offsets) else [],
                                 weights=a,shared=shared)
        rate = control["rate_per_s"]
        end,area = ([control[key]["minimum"][0],control[key]["maximum"][1]]
                    for key in ("end_J","integral_J_s"))

        def add(span,age):
            decay = _decay(rate*age)
            integral = [(1-v)/rate for v in decay] if rate else [age]
            for target,kernel in ((end,decay),(area,integral)):
                products = [q*v for q in span for v in kernel]
                target[0] += min(products)
                target[1] += max(products)

        if previous is not None:
            add(previous,t)
        if not timed:
            for m,q in zip(offsets,energies,strict=True):
                energy = sum(x*_number(y) for x,y in zip(a,q,strict=True))
                age = t-_number(m)
                if not 0 <= age <= t:
                    raise ValueError("pulse outside segment")
                add((energy,energy),age)
        history.append(dict(end_range_J=list(_outward(end)),
                            integral_range_J_s=list(_outward(area))))
        previous = end
        initial = [0]*len(a)
    return history
