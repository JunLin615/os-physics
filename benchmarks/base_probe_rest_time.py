"""Independent interval pole propagation of the stored fourth-pulse trial response."""
from math import inf, nextafter

from mpmath.ctx_iv import MPIntervalContext
import numpy as np
from scipy.sparse import csr_matrix

from .base_probe_staggered import CROSS, TAU


def primitive(iv, square):
    """Filtered unit ramp integral, distinct lag and oscillator poles."""
    tau = iv.mpf(TAU)
    s = iv.mpf(float(square))
    d = 20+s/10000
    a, b = 1/s, -(tau+d/s)/s
    c = (tau**2+tau*d/s+(d/s)**2-1/s)/s
    lag = -tau**2/(1/tau**2-d/tau+s)
    u, v = -c-lag, -b+lag/tau
    h = d*d/4-s
    if h < 0:
        freq = iv.sqrt(-h)
        r = (v+d*u/2)/freq

        def transient(t):
            return iv.exp(-d*t/2)*(u*iv.cos(freq*t)+r*iv.sin(freq*t))

    elif h > 0:
        fast = -d/2-iv.sqrt(h)
        slow = s/fast
        r = (v-fast*u)/(slow-fast)

        def transient(t):
            return r*iv.exp(slow*t)+(u-r)*iv.exp(fast*t)
    else:
        raise ArithmeticError("critical oscillator needs a confluent expression")

    def area(t):
        return a*t*t/2+b*t+c+lag*iv.exp(-t/tau)+transient(t) if t > 0 else iv.mpf(0)

    return area


def propagate(square, basis, force, read, windows, *, read_error=None):
    iv = MPIntervalContext()
    iv.dps = 35
    knots = [iv.mpf(float(x)) for x in CROSS.times]
    gates = [[iv.mpf(float(t)) for t in w] for w in windows]
    sums = [[iv.mpf(0) for _ in read] for _ in gates]
    # Extended dots with an absolute error allowance before conversion to interval.
    r = csr_matrix(read, dtype=np.longdouble)
    x = basis.astype(np.longdouble, order="C")
    proj = r @ x
    err = np.longdouble(1e-15)*(abs(r) @ abs(x))+np.longdouble(1e-300)
    if read_error is not None:
        err += np.longdouble(1.000001)*(read_error @ abs(x))
    for i, lam in enumerate(square):
        area = primitive(iv, lam)
        g = [iv.mpf(float(z)) for z in force[:, i]]
        if g[0] != 0:
            raise ValueError("expected zero initial force")
        slopes = [(y-x)/(b-a) for x, y, a, b in zip(g, g[1:], knots, knots[1:])]
        jumps = [s-p for s, p in zip(slopes, [iv.mpf(0)]+slopes)]
        coeff = [iv.mpf([nextafter(float(c-e), -inf), nextafter(float(c+e), inf)])
                 for c, e in zip(proj[:, i], err[:, i], strict=True)]
        for row, (a, b) in zip(sums, gates, strict=True):
            mean = sum(w*(area(b-t)-area(a-t)) for t, w in zip(knots, jumps))/(b-a)
            for j, value in enumerate(coeff):
                row[j] += value*mean
    return [[[nextafter(float(y.a), -inf), nextafter(float(y.b), inf)]
             for y in row] for row in sums]
