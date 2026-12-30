"""Transfer between two finite axial averages on a uniform rod with insulated tip."""

from fractions import Fraction as F
import math

import numpy as np
from scipy.special import erfc, erfcx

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


def _memory(age,d,alpha,gamma,beta):
    """Integral of the image kernel against exp(-beta*(age-s))."""
    if gamma>=beta:
        return np.exp(-beta*age)*_moments(age,d,alpha,gamma-beta)[0]
    # For negative shifted loss, the two complex terms are conjugate.
    # Keep the real exponent nonpositive before calling scaled erfc.
    active = age>0
    t = age[active]
    x = d/(2*np.sqrt(alpha*t))
    y = np.sqrt((beta-gamma)*t)
    out = np.zeros_like(age)
    out[active] = np.exp(-x*x-gamma*t)*erfcx(x+1j*y).real
    return out


def solve(*, times_s, near_K, ambient_K, length_m, position_m, near_width_m,
          far_width_m, diffusivity_m2_s, loss_per_s, near_error_K=0.,
          tip_pairs=4, width_pairs=32, clock_Hz=None, compare_point=False, knot_weights=None,
          near_lag_s=0., far_lag_s=0., timing_derivatives=False):
    """Linear near mean history, rod initially at ambient, no downstream forcing."""
    if type(compare_point) is not bool:
        raise ValueError("compare_point must be boolean")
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
    if (any(type(x) not in (int,float) or not 0<=x<math.inf for x in (near_lag_s,far_lag_s))
            or (near_lag_s and (not far_lag_s or near[0]!=ambient_K))
            or (compare_point and near_lag_s!=far_lag_s)):
        raise ValueError("use nonnegative lags, positive far lag and ambient start for near lag; "
                         "point comparison requires matched lags")
    ratio = near_lag_s/far_lag_s if far_lag_s else 1.
    if not math.isfinite(ratio) or (far_lag_s and not math.isfinite(1/far_lag_s)):
        raise ValueError("unrepresentable sensor rates")
    amplitude = ratio+abs(1-ratio)
    # Equal subspans ensure that each extra Dirichlet transfer has
    # nonnegative mass at most one even if the far sensor is wider.
    count = math.ceil(F(str(far_width_m))/F(str(near_width_m)))
    r = float(F(str(far_width_m))/(2*count))
    centres = [d+(2*i+1-count)*r for i in range(count)]
    source = near-ambient_K
    slope = np.diff(source)/np.diff(t)

    def kernel(age):
        mass, moment = np.zeros_like(age), np.zeros_like(age)
        for x, scale in _paths(L, centres, a, r, tip_pairs, width_pairs):
            m,p = _moments(age,x,alpha,gamma)
            if ratio!=1:
                memory = _memory(age,x,alpha,gamma,1/far_lag_s)
                # Filtered step is m-memory. The ramp loses lag times
                # this filtered step. Mix with the unfiltered response
                # to invert a first-order near sensor on the same input.
                p = p+(1-ratio)*(far_lag_s*(m-memory)-age*memory)
                m = m-(1-ratio)*memory
            mass += scale*m
            moment += scale*p
        return mass/count, moment/count

    if type(timing_derivatives) is not bool or (timing_derivatives and
            (knot_weights is None or near[0]!=ambient_K)):
        raise ValueError("timing derivatives need knot weights and ambient initial indication")
    if knot_weights is not None:
        queries = np.asarray(knot_weights,float)
        if (queries.ndim!=2 or not len(queries) or queries.shape[1]!=len(t)
                or not np.isfinite(queries).all()):
            raise ValueError("give finite contrast rows matching the near sample count")
        gradients = np.zeros_like(queries)
    if clock_Hz is None:
        output = np.zeros_like(t)
        for i, end in enumerate(t[1:],1):
            age = end-t[:i+1]
            mass, moment = kernel(age)
            dm = -np.diff(mass)
            output[i] = source[1:i+1]@dm + slope[:i]@(age[1:]*dm+np.diff(moment))
            if knot_weights is not None:
                # Right-end value plus the slope correction on each segment.
                right = (age[1:]*dm+np.diff(moment))/np.diff(t[:i+1])
                column = queries[:,i,None]
                gradients[:,:i] -= column*right
                gradients[:,1:i+1] += column*(dm+right)
    else:
        from scipy.signal import fftconvolve

        if type(clock_Hz) is not int or clock_Hz <= 0:
            raise ValueError("clock_Hz must be a positive integer")
        ticks = np.rint(t*clock_Hz).astype(np.int64)
        if not np.array_equal(ticks/clock_Hz,t) or np.any(np.diff(ticks)<=0):
            raise ValueError("supply increasing integer ticks divided by clock_Hz")
        grid = np.arange(int(ticks[-1])+1)/clock_Hz
        mass, moment = kernel(grid)
        jumps = np.zeros_like(grid)
        jumps[ticks[:-1]] = np.diff(np.diff(source)*clock_Hz/np.diff(ticks),prepend=0.)
        output = source[0]*mass[ticks]+fftconvolve(jumps,grid*mass-moment)[ticks]
        output[0] = 0.
        if knot_weights is not None:
            # Reverse the convolution, then transpose the slope jumps
            # and finally the conversion from knot values to slopes.
            for q,grad in zip(queries,gradients):
                used = np.flatnonzero(q)
                if not len(used) or used[-1]==0:
                    continue
                last = used[-1]
                knots = ticks[:last+1]
                n = knots[-1]+1
                samples = np.zeros(n)
                samples[knots] = q[:last+1]
                response = grid[:n]*mass[:n]-moment[:n]
                adj = fftconvolve(samples[::-1],response)[:n][::-1]
                adj[-1] = 0.
                ramp = -np.diff(adj[knots])*clock_Hz/np.diff(knots)
                grad[0] = q[:last+1]@mass[knots]
                grad[:last] -= ramp
                grad[1:last+1] += ramp
    mu = math.sqrt(gamma/alpha)
    gain = _steady(L,centres,a,r,mu)
    # Omitted factors are delayed by loss kernels of distance 2*shift.
    root = np.sqrt(alpha*t[1:])
    tip = tip_pairs*L
    def delay(distance):
        # Both the finite-time lossless mass and infinite-time lossy
        # mass bound the omitted factor at every positive sample.
        return np.minimum(erfc(distance/root),math.exp(-2*distance*mu))
    factor = delay(tip)
    if a != r:
        shift = width_pairs*a
        factor += delay(shift)+delay(tip+shift)
    tail = np.r_[0., amplitude*gain*factor*np.maximum.accumulate(abs(source))[1:]]
    radius = tail.copy()
    radius[1:] += amplitude*gain*near_error_K
    result = dict(far_K=(ambient_K+output).tolist(), rise_K=output.tolist(), steady_gain=gain,
                  far_subspans=count, image_radius_K=tail.tolist(), radius_K=radius.tolist())
    if knot_weights is not None:
        result.update(knot_sensitivities=gradients.tolist(),
                      image_fraction=np.r_[0.,amplitude*gain*factor].tolist())
    if timing_derivatives:
        from ._fin_timing import derivatives
        k = math.pi/(2*L)
        peak = (6**1.5*math.exp(-1.5)/math.sqrt(4*math.pi)*alpha
                *math.fsum((k/math.sin(k*x))**2 for x in centres)/count)
        result.update(time_sensitivities_K_s=derivatives(t,slope,queries,kernel).tolist(),
                      input_gain_bound=amplitude*gain,variation_half_s=amplitude*peak)
    if far_lag_s:
        result.update(near_lag_s=near_lag_s,far_lag_s=far_lag_s,
                      input_gain_bound=amplitude*gain)
    if compare_point:
        result["point_comparison"] = _comparison(
            t,source,output,tail,gain,L,d,a,b,centres,alpha,gamma,tip_pairs,clock_Hz,near_error_K)
    return result


def _comparison(t, source, output, tail, gain, L, d, a, b, centres, alpha, gamma, pairs, clock, error):
    """Separate steady gain and transient footprint effects against a point pair."""
    from .fin import _direct, _sampled

    args = (t, source, L, d, alpha, gamma, pairs, 0.)
    point = _direct(*args) if clock is None else _sampled(*args,clock)
    mu = math.sqrt(gamma/alpha)
    point_gain = _steady(L,[d],a,a,mu)
    if min(gain, point_gain) <= 0:
        raise ArithmeticError("cannot normalise underflowed steady gain")
    ratio = gain/point_gain
    # The narrower far footprint gives an extra positive delay. Its
    # normalised mean decreases with distributed loss.
    delay = abs(a-b)*(a+b)/(6*alpha)
    base_gain = point_gain if a>=b else gain
    sites = [d] if a>=b else centres
    k = math.pi/(2*L)
    peak = (6**1.5*math.exp(-1.5)/math.sqrt(4*math.pi)*alpha
            *math.fsum((k/math.sin(k*x))**2 for x in sites)/len(sites))
    slope = np.diff(source)/np.diff(t)
    low = np.r_[0., np.minimum.accumulate(np.minimum(0., slope))]
    high = np.r_[0., np.maximum.accumulate(np.maximum(0., slope))]
    low[1:] += min(0.,source[0])*peak/base_gain
    high[1:] += max(0.,source[0])*peak/base_gain
    if a>=b:
        low, high = -high, -low
    # Convolution of any bounded input error with the base kernel
    # has speed controlled by its absolute variation, at most 2*peak.
    uncertainty = 2*gain*error*min(1.,delay*peak/base_gain)
    point_tail = np.zeros_like(t)
    point_tail[1:] = (point_gain*np.minimum(erfc(pairs*L/np.sqrt(alpha*t[1:])),
                      math.exp(-2*pairs*L*mu))*np.maximum.accumulate(abs(source))[1:])
    radius = tail+ratio*point_tail+uncertainty
    if a == b:
        point = output
        radius[:] = 0.
    radius[0] = 0.
    return dict(steady_ratio=ratio, mean_delay_bound_s=delay,
                delayed="finite" if a>b else "point" if a<b else "neither",
                point_rise_K=point.tolist(), point_image_radius_K=point_tail.tolist(),
                matched_change_K=(output-ratio*point).tolist(),
                matched_radius_K=radius.tolist(),
                nominal_lower_K=(gain*delay*low).tolist(), nominal_upper_K=(gain*delay*high).tolist(),
                input_radius_K=uncertainty)
