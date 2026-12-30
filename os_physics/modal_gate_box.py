"""Dyadic interval propagation for a frozen set of mass-normalized modes."""
from fractions import Fraction as Q
from math import isqrt

import numpy as np


def _exact(x):
    # Fraction can retain fixed-width NumPy integers internally.
    if isinstance(x, np.floating):
        a, b = x.as_integer_ratio()
        return Q(int(a), int(b))
    value = Q(x)
    return Q(int(value.numerator), int(value.denominator))


def _encode(values, scale):
    """Integer midpoint and radius in units of 1/scale."""
    def pair(x):
        a = Q(x)*scale
        return a.numerator//a.denominator, int(a.denominator != 1)
    return np.vectorize(pair, otypes=[object, object])(values)


def _product(left, right, scale):
    a, u = left
    b, v = right
    value = a @ b
    error = abs(a) @ v+u @ (abs(b)+v)
    return value//scale, (error+value % scale+scale-1)//scale


def _transition(operator, dt, scale):
    """Scaling and squaring with an infinity-norm Taylor tail."""
    norm = max(abs(operator).sum(1))*dt
    halves = 0
    while norm > Q(1, 2):
        halves += 1
        norm /= 2
    # For ||Z|| <= 1/2, the remainder at degree m is no larger
    # than 2/(2**(m+1)*(m+1)!). Reserve one grid unit per entry.
    degree, denominator = 0, 2
    while denominator < 2*scale:
        degree += 1
        denominator *= 2*(degree+1)
    identity = np.eye(len(operator), dtype=object)*scale
    argument = _encode(operator*(dt/2**halves), scale)
    result = identity, np.zeros_like(identity)
    for j in range(degree, 0, -1):
        mid, radius = _product(argument, result, scale*j)
        result = identity+mid, radius
    result = result[0], result[1]+1
    for _ in range(halves):
        result = _product(result, result, scale)
    return result


def _lag_curvature(square, decay, tau, load, slope, mid, radius, r, scale):
    """Local filtered acceleration bound for an affine force, from left state."""
    q, v, y = (Q(mid[i], scale) for i in (0, 1, 4))
    eq, ev, ey = (Q(radius[i], scale) for i in (0, 1, 4))
    v, ev = v*r, ev*r
    accel = abs(load-square*q-decay*v)+square*eq+decay*ev
    # z = q' - slope/square obeys the unforced oscillator. Its
    # displacement impulse response is bounded by 1/sqrt(square).
    inv = Q(isqrt(scale**2//square)+1, scale)
    if decay**2 >= 4*square:
        # Difference of two decays, or its repeated-root limit:
        # convolve exp(-fast*t) with exp(-slow*t) <= 1.
        inv = min(inv, 2/decay)
    drift = slope/square
    bound = abs(v-drift)+ev+accel*inv
    # y' is a convex average of y'(0) and the velocity history.
    initial = abs((q-y)/tau-drift)+(eq+ey)/tau
    limit = (bound+max(bound, initial))/tau
    return Q(-(-limit*scale//1), scale)


def _mode(square, decay, tau, times, force, edges, scale, *, local=False, checkpoints=None):
    """Local coordinates q, v/r, F/r², F'/r³, filtered q, r times area."""
    exponent = (square.numerator.bit_length()-square.denominator.bit_length())//2
    r = Q(2)**exponent
    op = np.full((6, 6), Q(0), object)
    op[0, 1] = op[1, 2] = op[2, 3] = r
    op[1, 0], op[1, 1] = -square/r, -decay
    if tau is None:
        op[5, 0] = r
    else:
        op[4, 0], op[4, 4], op[5, 4] = 1/tau, -1/tau, r
    # A coarse integration from rest sees the same piecewise affine
    # drive. Its state is valid at each parent boundary, without
    # propagating interval wrapping across previous refined children.
    anchors = {} if checkpoints is None else dict(zip(checkpoints, checkpoints[1:]))
    restart = None
    transitions = {}
    mid, radius = np.zeros((2, 6), dtype=object)
    i = 0
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        if a == times[i+1]:
            i += 1
        if restart is not None and a == restart[0]:
            _, mid, radius = restart
            restart = None
        slope = (force[i+1]-force[i])/(times[i+1]-times[i])
        load = force[i]+(a-times[i])*slope
        curvature = (_lag_curvature(square, decay, tau, load, slope, mid, radius, r, scale)
                     if local else None)
        mid[2:4], radius[2:4] = _encode([load/r**2, slope/r**3], scale)
        mid[5] = radius[5] = 0
        if a in anchors and anchors[a] != b:
            width = anchors[a]-a
            if width not in transitions:
                transitions[width] = _transition(op, width, scale)
            restart = (anchors[a], *_product(transitions[width], (mid, radius), scale))
        if b-a not in transitions:
            transitions[b-a] = _transition(op, b-a, scale)
        mid, radius = _product(transitions[b-a], (mid, radius), scale)
        output = 0 if tau is None else 4
        value, error = Q(mid[output], scale), Q(radius[output], scale)
        if tau is None:
            velocity, uncertainty = Q(mid[1], scale)*r, Q(radius[1], scale)*r
        else:
            velocity = (Q(mid[0], scale)-value)/tau
            uncertainty = (Q(radius[0], scale)+error)/tau
        yield Q(mid[5], scale)/r, Q(radius[5], scale)/r, value, error, velocity, uncertainty, curvature


def averages(square, decay, projection, times, force, windows, tau=None, *, bits=160, initial=0):
    """Bound the projected mean in each gate, from mechanical rest.

    Use squared angular frequencies in s^-2, modal damping coefficients
    in s^-1, time in s and force per unit modal mass at the drive knots.
    Returns (low, high) Fraction pairs. Only the supplied mode set and
    its piecewise affine drive are enclosed. Supply omitted modes alone
    to bound their contribution to a truncated result. A matrix of
    projection rows returns one such list per row, sharing transitions.
    For a lagged readout give its initial indication at the first drive
    time, either one value for all rows or a vector of initial values.
    Use zero for a difference with identical sensor memory.
    """
    return _bounds(square, decay, projection, times, force, windows, tau, bits, Q(), Q(), initial=initial)


def clock_averages(square, decay, projection, times, force, windows, tau=None, *,
                   offset_s, rate, bits=160, contrasts=None, initial=0, affine=False):
    """Enclose gate means for every affine clock t -> rate*t + offset_s.

    Supply ordered (minimum, maximum) pairs for offset in seconds and
    positive dimensionless rate. Only gate times change. All other inputs
    and the return format follow averages(). Supply contrasts as rows of
    signed gate weights to return one pair per row instead, for a shared
    clock. Unweighted gate bounds remain available via identity rows.
    With affine=True return (center, offset, rate, remainder) per
    objective instead. Multiply offset and rate by their normalized
    coordinates in [-1,1] and add to center, with error at most remainder.
    Share both coordinates across drives on the same clock rectangle.
    """
    u, v = map(_exact, offset_s)
    r, s = map(_exact, rate)
    if u > v or not 0 < r <= s:
        raise ValueError("ordered offsets and positive ordered rates required")
    windows = [(_exact(a), _exact(b)) for a, b in windows]
    times = list(map(_exact, times))
    if len(times) < 2 or any(min(r*a, s*a)+u < times[0] or max(r*b, s*b)+v > times[-1]
                             for a, b in windows):
        raise ValueError("drive must cover every clock")
    factor, shift = (r+s)/2, (u+v)/2
    center = [(factor*a+shift, factor*b+shift) for a, b in windows]
    return _bounds(square, decay, projection, times, force, center, tau, bits,
                   (v-u)/2, (s-r)/2, windows, contrasts, initial, affine)


def _bounds(square, decay, projection, times, force, windows, tau, bits,
            offset_radius, rate_radius, labels=None, contrasts=None, initial=0, affine=False,
            waveform=False, local=False, checkpoints=None):
    if type(bits) is not int or bits < 32:
        raise ValueError("use at least 32 integer precision bits")
    times = list(map(_exact, times))
    windows = [(_exact(a), _exact(b)) for a, b in windows]
    if (len(times) < 2 or any(a >= b for a, b in zip(times, times[1:])) or not windows
            or any(not times[0] <= a < b <= times[-1] for a, b in windows)):
        raise ValueError("increasing drive times and positive covered gates required")
    if tau is not None:
        tau = _exact(tau)
        if tau <= 0:
            raise ValueError("positive sensor lag required")
    if np.shape(force) != (len(times), len(square)):
        raise ValueError("one force per knot and mode required")
    edges = sorted(set(times).union(*windows))
    rows = np.asarray(projection, object)
    single = rows.ndim == 1
    if single:
        rows = rows[None, :]
    if rows.ndim != 2 or not len(rows) or rows.shape[1] != len(square):
        raise ValueError("give a vector or rows of modal projections")
    rows = np.vectorize(_exact, otypes=[object])(rows)
    prefix = np.full((len(rows), len(edges), 2), Q(0), object)
    values = np.zeros_like(prefix)
    velocities = np.zeros_like(prefix)
    curvature = np.full(len(rows), Q(0), object)
    local = local and waveform and tau is not None
    if local:
        curvature = np.full((len(rows), len(edges)-1), Q(0), object)
    jerk = np.full(len(rows), Q(0), object)
    memory = np.asarray(initial, object)
    if memory.ndim == 0:
        memory = np.full(len(rows), memory.item(), object)
    if memory.shape != (len(rows),):
        raise ValueError("give one initial indication or one per projection")
    memory = np.vectorize(_exact, otypes=[object])(memory)
    if any(memory):
        if tau is None:
            raise ValueError("initial indication requires a sensor lag")
        # E = exp(-elapsed/tau) and local integral divided by tau.
        op = np.array([[-1/tau, 0], [1/tau, 0]], object)
        scale = 2**bits
        mid, radius = np.array([scale, 0], object), np.zeros(2, object)
        values[:, 0, 0] = memory
        velocities[:, 0, 0] = -memory/tau
        curvature += (abs(memory)[:, None] if local else abs(memory))/tau**2
        jerk += abs(memory)/tau**3
        for i, (a, b) in enumerate(zip(edges, edges[1:]), start=1):
            mid[1] = radius[1] = 0
            mid, radius = _product(_transition(op, b-a, scale), (mid, radius), scale)
            values[:, i, 0] = memory*Q(mid[0], scale)
            values[:, i, 1] = abs(memory)*Q(radius[0], scale)
            velocities[:, i] = values[:, i]*[-1/tau, 1/tau]
            prefix[:, i, 0] = memory*(tau*Q(mid[1], scale))
            prefix[:, i, 1] = abs(memory)*(tau*Q(radius[1], scale))
    for k, d, p, f in zip(square, decay, rows.T, np.asarray(force, object).T, strict=True):
        k, d = _exact(k), _exact(d)
        if k <= 0 or d < 0:
            raise ValueError("positive squared frequencies and nonnegative damping required")
        if not any(p):
            continue
        loads = list(map(_exact, f))
        if labels is not None or waveform:
            # The energy inequality applied to q' bounds filtered curvature.
            variation = abs(loads[0])+sum(abs(x-y) for x, y in zip(loads, loads[1:]))
            if tau is not None:
                jerk += 2*abs(p)*variation/tau
                inv = Q(isqrt(2**(2*bits)//k)+1, 2**bits)
                variation *= min(1, 2*inv/tau)
            if not local:
                curvature += abs(p)*variation
        pieces = _mode(k, d, tau, times, loads, edges, 2**bits, local=local, checkpoints=checkpoints)
        weights = np.column_stack((p, abs(p)))
        for i, (mid, radius, value, error, v, e, bound) in enumerate(pieces, start=1):
            if local:
                curvature[:, i-1] += abs(p)*min(variation, bound)
            velocities[:, i] += weights*[v, e]
            values[:, i] += weights*[value, error]
            prefix[:, i] += weights*[mid, radius]
    if waveform:
        return edges, values, curvature
    result = [_gates(edges, windows, labels, tau, offset_radius, rate_radius, contrasts,
                     *state, affine=affine) for state in zip(prefix, values, velocities, curvature, jerk, strict=True)]
    return result[0] if single else result


def _gates(edges, windows, labels, tau, offset_radius, rate_radius, contrasts,
           prefix, values, velocities, curvature, jerk, *, affine=False):
    # Prefix sums are exact. Difference the radii to charge only
    # increments in the requested gate, including for overlapping gates.
    prefix = prefix.cumsum(axis=0)
    index = {x: i for i, x in enumerate(edges)}
    result = []
    for a, b in windows:
        mid, radius = (prefix[index[b]]-prefix[index[a]])/(b-a)
        if labels is not None:
            # Differentiate the normalized integral with respect to
            # offset and scale, preserving the motion of both endpoints.
            left, right = labels[len(result)]
            ya, ea = values[index[a]]
            yb, eb = values[index[b]]
            du = abs(yb-ya)+ea+eb
            dr = (abs(right*yb-left*ya-(right-left)*mid)
                  + abs(left)*ea+abs(right)*eb+(right-left)*radius)
            linear = (offset_radius*du+rate_radius*dr)/(b-a)
            radius += linear
            # Average squared time displacement is convex in each clock
            # parameter. The two relative signs cover all four corners.
            def mean_square(change):
                x, y = offset_radius+left*change, offset_radius+right*change
                return (x*x+x*y+y*y)/3
            variance = max(mean_square(rate_radius), mean_square(-rate_radius))
            remainder = curvature*variance/2
            if tau is not None:
                # Integrate y'' times the squared time displacement by
                # parts once. The interior term reuses the linear bound.
                va, ua = velocities[index[a]]
                vb, ub = velocities[index[b]]
                x = offset_radius+abs(left)*rate_radius
                y = offset_radius+abs(right)*rate_radius
                boundary = ((abs(va)+ua)*x*x+(abs(vb)+ub)*y*y)/(2*(b-a))
                # For adjacent times factor the difference of squares.
                change = rate_radius*(right-left)/(b-a)
                nearby = ((abs(vb-va)+ua+ub)*y*y/(2*(b-a))
                          + (abs(va)+ua)*(x+y)*change/2)
                boundary = min(boundary, nearby)
                quadratic = boundary+change*linear
                cubic = jerk*max(x, y)*variance/6
                remainder = min(remainder, quadratic+cubic)
            radius += remainder
        if affine:
            offset = offset_radius*(yb-ya)/(b-a)
            rate = rate_radius*(right*yb-left*ya-(right-left)*mid)/(b-a)
            result.append((mid, offset, rate, radius-abs(offset)-abs(rate)))
        else:
            result.append((mid-radius, mid+radius))
    if contrasts is None:
        return result
    weights = np.asarray(contrasts, object)
    if weights.ndim != 2 or weights.shape[1] != len(windows) or not len(weights):
        raise ValueError("give a nonempty matrix with one column per gate")
    return [_contrast(list(map(_exact, row)), windows, labels, index, prefix, values,
                      velocities, curvature, result, offset_radius, rate_radius, affine)
            for row in weights]


def _contrast(row, windows, labels, index, prefix, values, velocities, curvature,
              separate, offset_radius, rate_radius, affine):
    # Work with one area primitive. Collect signed coefficients before
    # bounding errors so adjacent and overlapping windows can cancel.
    edges = {}
    relative = (labels[0][1]-labels[0][0])/(windows[0][1]-windows[0][0])
    low = high = Q()
    for weight, (a, b), (left, right), item in zip(row, windows, labels, separate, strict=True):
        span = b-a
        for time, label, sign in ((a, left, -1), (b, right, 1)):
            edges[index[time], label] = edges.get((index[time], label), Q())+sign*weight/span
        if affine:
            high += abs(weight)*item[3]
        else:
            lo, hi = item
            low += min(weight*lo, weight*hi)
            high += max(weight*lo, weight*hi)
    # A common relative duration change divides the whole numerator.
    # Center primitive increments have independent dyadic radii.
    center = error = du = dr = Q()
    coefficients = [Q()]*len(prefix)
    for (i, label), c in edges.items():
        coefficients[i] += c
        center += c*prefix[i, 0]
        y, e = values[i]
        v, u = velocities[i]
        du += c*y
        dr += c*label*y
        delta = offset_radius+rate_radius*abs(label)
        error += abs(c)*delta*(e+delta*((abs(v)+u)/2+delta*curvature/6))
    suffix = Q()
    for i in range(len(prefix)-1, 0, -1):
        suffix += coefficients[i]
        error += abs(suffix)*(prefix[i, 1]-prefix[i-1, 1])
    if affine:
        # Factor out the affine approximation to (center+du*u+dr*r)
        # divided by (1+relative*r). Its residual includes the product
        # of the duration change with both first-order terms.
        offset = du*offset_radius
        rate = (dr-relative*center)*rate_radius
        change = rate_radius*relative
        residual = (error+change*(abs(offset)+abs(rate)))/(1-change)
        return center, offset, rate, min(high, residual)
    error += abs(du)*offset_radius+abs(dr-relative*center)*rate_radius
    radius = error/(1-rate_radius*relative)
    return max(low, center-radius), min(high, center+radius)
