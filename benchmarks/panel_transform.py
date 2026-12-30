"""Strip with a finite sink and wire, independent Laplace-domain boundary solve."""
import argparse
import json
import math

import numpy as np
from scipy.optimize import brentq

from .panel_robin import STRIP


def trace(n, sink=1000., wire=.002, shield=True, *, distributed=False):
    """Return the transformed bead rise for a unit step of the prescribed flux."""
    if type(n) is not int or n < 2 or not 0 <= sink < np.inf or not 0 <= wire < np.inf:
        raise ValueError("use at least two modes and finite nonnegative sink and wire")
    # Unnormalized Neumann cosines on y/L. Project both the contact and
    # the missing film on the same cut. Keep even and constant modes.
    j = np.arange(n)
    lo, hi = STRIP
    def moment(k):
        return hi*np.sinc(hi*k)-lo*np.sinc(lo*k)
    strip = .5*(moment(j[:, None]+j)+moment(j[:, None]-j))
    norm = np.where(j == 0, 1., .5)
    rhs = np.zeros(n+1)
    rhs[1:n:2] = -4/(np.pi*j[1::2])**2
    block = np.zeros((n+1, n+1), complex)
    block[:-1, :-1] = (1.-.1*shield)*strip
    block[:-1, -1] = block[-1, :-1] = -moment(j)
    bi = sink/1000

    def response(s):
        # X''=u²X, X'(0)=Bi X(0). Hyperbolic ratio avoids overflow.
        u = np.sqrt((np.pi*j)**2+10*s)
        t = np.tanh(u)
        admittance = .1*u*(u*t+bi)/(u+bi*t)
        a = block.copy()
        a[j, j] += norm*(.1+admittance)
        # Eliminate wire, retaining the frequency-dependent admittance.
        lead = .02-.02**2/(.04+wire*s)
        if distributed and wire:
            z = np.sqrt(wire*s/.01)
            lead = .01*z/np.tanh(z)
        a[-1, -1] = (hi-lo)+.00205*s+lead
        return np.linalg.solve(a, rhs)[-1]/s

    return response


def invert(transform, time, order=20, shift=12.):
    """Real inverse by trapezoids on Re(s)=shift/time with Euler averaging."""
    if (type(order) is not int or order < 1 or not 0 < time < np.inf
            or not 0 < shift < np.inf):
        raise ValueError("check positive Euler order, time and shift")
    samples = [(-1)**k*transform((shift+1j*np.pi*k)/time).real for k in range(2*order+1)]
    samples[0] *= .5
    partial = np.cumsum(samples)[order:]
    weights = [math.comb(order, k)/2**order for k in range(order+1)]
    return float(np.exp(shift)/time*(partial @ weights))


def compare(n, order=20, sink=1000., wire=.002, shield=True, crossings=False, threshold=.45,
            *, distributed=False):
    if not 0 < threshold < np.inf:
        raise ValueError("give a positive finite threshold rise")
    response = trace(n, sink, wire, shield, distributed=distributed)
    def step(t):
        return invert(response, t, order)
    switch = step(.1)
    row = dict(modes=n, order=order, distributed=distributed, sink_W_m2K=sink, wire_J_K=wire, shield=shield,
               switch_K=switch, final_K=step(.2)-switch, late_K=step(5.)-step(4.9))
    if crossings:
        # Only roots bracketed by the observed phase endpoints. No uniqueness
        # assumption, no inference of absence from equal endpoint signs.
        row["threshold_rise_K"] = threshold
        row["bracketed_s"] = []
        for left, right, a, b in ((0., .1, 0., switch), (.1, .2, switch, row["final_K"])):
            def residual(t):
                if t == left or t == right:
                    return (a if t == left else b)-threshold
                return step(t)-(step(t-.1) if t > .1 else 0.)-threshold
            row["bracketed_s"].append(brentq(residual, left, right, xtol=1e-10)
                                      if (a-threshold)*(b-threshold) <= 0 else None)
    return row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--modes", type=int, nargs="+", default=[16, 32, 64])
    p.add_argument("--order", type=int, nargs="+", default=[12, 20])
    p.add_argument("--sink", type=float, default=1000.)
    p.add_argument("--wire", type=float, default=.002)
    p.add_argument("--unshielded", action="store_true")
    p.add_argument("--distributed", action="store_true")
    p.add_argument("--crossings", action="store_true")
    p.add_argument("--threshold", type=float, default=.45)
    a = p.parse_args()
    for n in a.modes:
        for order in a.order:
            print(json.dumps(compare(n, order, a.sink, a.wire, not a.unshielded,
                                     a.crossings, a.threshold, distributed=a.distributed),
                             allow_nan=False), flush=True)
