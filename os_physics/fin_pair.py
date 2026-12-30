"""Transfer between two finite axial averages on a uniform rod with insulated tip."""

from fractions import Fraction as F
import math

import numpy as np
from scipy.special import erfc

from .fin import _images, _moments


def _paths(length, centres, a, r, tip_pairs, width_pairs):
    for centre in centres:
        for x, sign in _images(length, centre, tip_pairs):
            if a == r:
                yield x, sign
            else:
                for j in range(width_pairs):
                    base = x+(2*j+1)*a
                    yield base-r, sign*a/r
                    yield base+r, -sign*a/r


def _steady(length, centres, a, r, mu):
    if not mu:
        return 1.
    ratio = (a/r*math.exp(-mu*(a-r))*(-math.expm1(-2*mu*r))/(-math.expm1(-2*mu*a))
             if mu*a and mu*r else 1.)
    values = (math.exp(-mu*c)+math.exp(-mu*(2*length-c)) for c in centres)
    return ratio*math.fsum(values)/(len(centres)*(1+math.exp(-2*mu*length)))


def solve(*, times_s, near_K, ambient_K, length_m, position_m, near_width_m,
          far_width_m, diffusivity_m2_s, loss_per_s, near_error_K=0.,
          tip_pairs=4, width_pairs=32):
    """Linear near mean history, rod initially at ambient, no downstream forcing."""
    t, near = np.asarray(times_s,float), np.asarray(near_K,float)
    if (t.ndim != 1 or len(t)<2 or t[0] != 0 or not np.all(np.diff(t)>0)
            or near.shape != t.shape or not np.all(np.isfinite(t))
            or not np.all(np.isfinite(near)) or min(near)<=0):
        raise ValueError("give increasing times from zero and matching positive near means")
    if (any(type(x) not in (int,float) or not 0 < x < math.inf for x in
            (ambient_K, length_m, position_m, near_width_m, far_width_m, diffusivity_m2_s))
            or not 0 <= loss_per_s < math.inf or not 0 <= near_error_K < math.inf
            or any(type(n) is not int or n<1 for n in (tip_pairs,width_pairs))):
        raise ValueError("check rod, temperatures, losses, uncertainty and image counts")
    L,d,alpha,gamma = length_m,position_m,diffusivity_m2_s,loss_per_s
    a,b = near_width_m/2,far_width_m/2
    if not (0<a<L and 0<b<min(d,L-d)):
        raise ValueError("near span must end before the tip, far span strictly between centre and tip")
    # Equal subspans ensure that each extra Dirichlet transfer has
    # nonnegative mass at most one even if the far sensor is wider.
    count = math.ceil(F(str(far_width_m))/F(str(near_width_m)))
    r = float(F(str(far_width_m))/(2*count))
    centres = [d+(2*i+1-count)*r for i in range(count)]
    source = near-ambient_K
    slope = np.diff(source)/np.diff(t)
    output = np.zeros_like(t)
    for i, end in enumerate(t[1:],1):
        age = end-t[:i+1]
        mass, moment = np.zeros_like(age), np.zeros_like(age)
        for x, scale in _paths(L, centres, a, r, tip_pairs, width_pairs):
            m,p = _moments(age,x,alpha,gamma)
            mass += scale*m
            moment += scale*p
        dm = -np.diff(mass)
        output[i] = (source[1:i+1]@dm + slope[:i]@(age[1:]*dm+np.diff(moment)))/count
    gain = _steady(L,centres,a,r,math.sqrt(gamma/alpha))
    # Omitted factors are delayed by loss kernels of distance 2*shift.
    root = np.sqrt(alpha*t[1:])
    tip = tip_pairs*L
    factor = erfc(tip/root)
    if a != r:
        shift = width_pairs*a
        factor += erfc(shift/root)+erfc((tip+shift)/root)
    tail = np.r_[0., gain*factor*np.maximum.accumulate(abs(source))[1:]]
    radius = tail.copy()
    radius[1:] += gain*near_error_K
    return dict(far_K=(ambient_K+output).tolist(), rise_K=output.tolist(), steady_gain=gain,
                far_subspans=count, image_radius_K=tail.tolist(), radius_K=radius.tolist())
