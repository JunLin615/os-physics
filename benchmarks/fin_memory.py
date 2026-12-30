"""Necessary sample error with arbitrary bounded initial profiles downstream of TC2."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.signal import fftconvolve
from scipy.special import erf

from .fin_causal import C, L, M, RHO, image_tail, integrals, records


def transfer(t, near, d, alpha, tick_us=10000):
    """Superpose the initial step and slope jumps on a regular grid."""
    if type(tick_us) is not int or not 1 <= tick_us <= 10**9:
        raise ValueError("give the transfer grid in integer microseconds")
    ticks = np.rint(t*1e6/tick_us).astype(int)
    if (len(t) < 2 or ticks[0] or not np.all(np.diff(ticks) > 0)
            or (tick_us != 10000 and ticks[-1] > 10**7) or not np.array_equal(t, ticks*tick_us/1e6)
            or t.shape != near.shape or not np.isfinite(near).all()):
        raise ValueError("need finite data at increasing ticks from zero, at most 10^7 custom grid steps")
    grid = np.arange(ticks[-1]+1)*tick_us/1e6
    mass, moment = integrals(grid, d, alpha)
    jumps = np.zeros_like(grid)
    jumps[ticks[:-1]] = np.diff(np.diff(near)/np.diff(t), prepend=0.)
    signal = near[0]*mass[ticks]+fftconvolve(jumps, grid*mass-moment)[ticks]
    signal[0] = 0.
    return signal, mass[ticks]


def memory(t, d, alpha):
    """Survival from a unit initial field, absorbing near end and no tip."""
    x = np.divide(d, 2*np.sqrt(alpha*t), out=np.full_like(t, np.inf, dtype=float), where=t > 0)
    return np.exp(-alpha*M*M*t)*erf(x)


def startup(t, d, alpha, tau, gain):
    """Bound the combined rod, near and far memories in near signal units."""
    if tau == 0:
        return memory(t, d, alpha)
    r = np.exp(-t/(2*tau))
    # Old initial-field contribution, far sensor memory and subtracted near memory.
    old = memory(t/2, d, alpha)
    return np.minimum(1., r+old) + r*r + np.minimum(gain, gain*r+old)


def envelope(t, a, slope):
    """Smallest sup distance of a piecewise linear trace to a slope-limited one."""
    excess = 0.
    for sign in (-1., 1.):
        z = sign*a-slope*t
        excess = max(excess, np.max(z-np.minimum.accumulate(z)))
    return .5*excess


def variation(t, a, alpha, lo, gain, tail, slew):
    """Affine bounds (constant, coefficient of near uncertainty) on G*E*A'."""
    peak = 6**1.5*np.exp(-1.5)/np.sqrt(4*np.pi)*alpha/lo**2
    lines = [(gain*slew, 0.)]
    for slope in (0., .01, .025, .05, .1, .2, .4):
        lines.append((gain*slope+tail*slew+2*peak*envelope(t, a, slope), 2*peak))
    return lines


def peak_sum(alpha, lo, hi, length):
    """Bound the sum of individual peak densities, including all reflected images."""
    if not 0 < lo <= hi < length or not 0 < alpha < np.inf:
        raise ValueError("check effective spacing, length and diffusivity")
    total = 1/lo**2
    for x in (2*length-hi, 2*length+lo):
        total += 1/x**2+1/(2*length*x)
    return 6**1.5*np.exp(-1.5)/np.sqrt(4*np.pi)*alpha*total


def rough_variation(t, a, peaks, gain):
    """Bound G*E*A' without assuming a physical slope limit on the near indication."""
    return [(gain*s+2*peaks*envelope(t, a, s), 2*peaks)
            for s in (0., .01, .025, .05, .1, .2, .4, .8, 1.)]


def kernel_slope(alpha, lo, decay):
    """Uniform derivative bound for the direct kernel with loss up to decay."""
    if not (0 < alpha < np.inf and 0 < lo < np.inf and 0 <= decay < np.inf):
        raise ValueError("check diffusivity, effective spacing and decay")
    # x = d²/(4 alpha t). Extremize x^(5/2) (x-3/2) exp(-x).
    x = (5+np.array([-1, 1])*np.sqrt(10))/2
    scale = 4*alpha/lo**2
    peak = 1.5**1.5*np.exp(-1.5)
    return scale/np.sqrt(np.pi)*(scale*max(x**2.5*abs(x-1.5)*np.exp(-x))+decay*peak)


def mean_shift(skew, width):
    """Maximum mean absolute displacement over a centred rectangular sample."""
    if not (0 <= skew < np.inf and 0 <= width < np.inf):
        raise ValueError("finite nonnegative skew and width required")
    return skew if skew >= width/2 else width/4+skew*(skew/width)


def triangular_shift(skew, width):
    """Mean absolute displacement for a symmetric triangular aperture."""
    if not (0 <= skew < np.inf and 0 <= width < np.inf):
        raise ValueError("finite nonnegative skew and width required")
    if skew >= width/2:
        return skew
    return skew + width/6*(1-2*skew/width)**3


def paired_shift(near, far, near_triangle, far_triangle):
    """Mean separation under common quantiles for fixed centred apertures."""
    if not (0 <= near < np.inf and 0 <= far < np.inf):
        raise ValueError("finite nonnegative widths required")
    if near_triangle == far_triangle:
        return abs(near-far)/(6 if near_triangle else 4)
    triangle, box = (near, far) if near_triangle else (far, near)
    # On the positive half let v=sqrt(2*(1-p)). The integrand is
    # v*(1-v)*abs(triangle-box*(1+v)), v in [0,1].
    mean = triangle/6-box/4
    if box < triangle < 2*box:
        r = (triangle-box)/box
        return box*r**3*(2-r)/6-mean
    return abs(mean)


def ambient_time(hi, alpha, decay, lag, mismatch, upper_decay=None):
    """Seconds of sensitivity to uniform ambient slew in near-channel units."""
    upper = decay if upper_decay is None else upper_decay
    if not (0 < hi < np.inf and 0 < alpha < np.inf and 0 < decay <= upper < np.inf
            and 0 <= mismatch <= lag < np.inf):
        raise ValueError("check distance, diffusivity, loss and lag bounds")
    # Exact finite gain g >= half-line gain. The mass of the temperature
    # response to unit distributed forcing is (1-g)/decay.
    lost = -np.expm1(-hi*np.sqrt(decay/alpha))
    worst = -np.expm1(-hi*np.sqrt(upper/alpha))
    return lost/decay + lag*worst + mismatch*(1-worst)


def reference_time(t, hi, alpha, decay, upper_decay, mismatch):
    """Common additive drift in both excess indications, zero at startup."""
    t = np.asarray(t, float)
    if not np.isfinite(t).all() or np.any(t < 0):
        raise ValueError("nonnegative finite time required")
    transient = ambient_time(hi, alpha, decay, mismatch, mismatch, upper_decay)
    lost = -np.expm1(-hi*np.sqrt(upper_decay/alpha))
    return np.minimum(t+mismatch, transient+lost*t)


def old_mass(age, hi, alpha, decay, lag, gain):
    """Half-line diffusion and exponential delay, probability mass older than age."""
    if not (hi > 0 and alpha > 0 and decay > 0 and lag >= 0 and gain >= 0):
        raise ValueError("invalid old response parameters")
    best = np.full_like(age, gain, dtype=float)
    for split in (.4, .6, .75, .9, 1.):
        x = np.maximum(age*split, 1e-12)
        tail = hi*np.exp(-decay*x)/(decay*np.sqrt(4*np.pi*alpha*x**3))
        if lag:
            tail += gain*np.exp(-np.maximum(age, 0)*(1-split)/lag)
        best = np.where(age > 1e-12/split, np.minimum(best, tail), best)
    return best


def integrated_slew(width, slew, gain, peaks):
    """Bound filtered chord error using the area of each signed Lipschitz tent."""
    if not all(0 <= x < np.inf for x in (width, slew, gain, peaks)):
        raise ValueError("check knot spacing, slew, absolute gain and peak sum")
    return min(gain*slew*width/2, slew*width/4*(gain+2*width*peaks))


def centred_slew(widths, slew, gain, peaks):
    """Price centred signed tents and keep the excess area of wider intervals."""
    w = np.asarray(widths, dtype=float)
    if w.ndim != 1 or not len(w) or not np.all((w > 0) & np.isfinite(w)):
        raise ValueError("positive finite interval widths required")
    cap = integrated_slew(max(w), slew, gain, peaks)
    # For threshold h the mean term costs h*gain + peaks*sum(w*(w-h)+).
    # Its piecewise-linear minimum lies at a knot (or zero).
    ordered = np.sort(w)[::-1]
    h = np.r_[ordered, 0.]
    # Accumulate nonnegative differences to avoid cancellation near uniform grids.
    extra = np.r_[0., np.cumsum(np.cumsum(ordered)*(-np.diff(h)))]
    mean = min(h*gain+peaks*extra)
    return min(cap, slew*(mean/4+max(w)**2*peaks/8))


def missing_knot(t, a, slew):
    """Excess height and area over the ordinary error band for one bad near sample."""
    dt = np.diff(t)
    width = .5*(np.r_[0., dt]+np.r_[dt, 0.])
    height = np.zeros(len(t))
    for sign in (-1, 1):
        delta = sign*np.diff(a)
        left = np.r_[np.inf, slew*dt-delta]
        right = np.r_[slew*dt+delta, np.inf]
        height = np.maximum(height, np.minimum(left, right))
    return float(max(height)), float(max(width*height))


def loss_remainder(low, high, distance=None):
    """L1 error of linear interpolation in the decay rate."""
    # max exp(-x) x(1+x) at the golden ratio.
    x = (1+np.sqrt(5.))/2
    if distance is not None:
        lo, hi = distance
        if not 0 < lo <= hi < np.inf or not 0 < low <= high < np.inf:
            raise ValueError("positive ordered effective distances and losses required")
        # The integral of t² times a decaying positive kernel is largest
        # at the lowest loss. Only the corresponding x interval is needed.
        x = min(max(x, M*lo*np.sqrt(low)), M*hi*np.sqrt(low))
    return np.exp(-x)*x*(1+x)*((high-low)/low)**2/32


def drift_cost(support):
    """Exact support functions for additional TC3 zero drift from t=0."""
    def one(items):
        weights = {}
        for row in items:
            t = F(row["time_s"])
            weights[t] = weights.get(t, F(0))+row["sign"]*F(row["price"])
        slope = abs(sum((t*w for t, w in weights.items()), F(0)))
        cost = total = F(0)
        for t in sorted(weights, reverse=True):
            if total:
                cost += (last-t)*abs(total)
            total += weights[t]
            last = t
        if total:
            cost += last*abs(total)
        return slope, cost

    samples = [row for row in support if "run" in row]
    shared = one(samples)
    separate = [one([row for row in samples if row["run"] == r])
                for r in sorted({row["run"] for row in samples})]
    return dict(shared_affine=shared[0], shared_lipschitz=shared[1],
                separate_affine=sum((x[0] for x in separate), F(0)),
                separate_lipschitz=sum((x[1] for x in separate), F(0)))


def downward(bound):
    value = float(bound)
    return float(np.nextafter(value, -np.inf)) if F(value) > bound else value


def drift_floors(rows, rate):
    """Price drift against every surviving disjoint inequality in each cell."""
    if not 0 <= rate < np.inf:
        raise ValueError("nonnegative finite rate in K/s required")
    result = {}
    for row in rows:
        if row.get("robust_K", 1.) == 0.:
            return {name: 0. for name in drift_cost([])}
        for check in [row["dual"], *row.get("additional_checks", [])]:
            for name, cost in drift_cost(check["support"]).items():
                lower = max(F(0), F(check["exact_K"])-F(rate)*cost)
                result[name] = min(result.get(name, np.inf), downward(lower))
    return result


def dual_floor(A, rhs, weights, fixed, runs):
    """Lower bound for the binary LP, independent of reported solver optimality."""
    prices = {i: F(x) for i, x in enumerate(weights) if x < 0}
    # Each multiplier is nonpositive and every budget coefficient is nonpositive.
    # Scale toward zero so the budget coefficient of the reduced cost is >= 0.
    divisor = max(F(1), sum(x*F(A[i, -1]) for i, x in prices.items()))
    prices = {i: x/divisor for i, x in prices.items()}
    bound = sum((x*F(rhs[i]) for i, x in prices.items()), F(0))
    # Each corner gain is bounded by the sum, each signed product by half that.
    g = F(rhs[0])
    bounds = [(0, g), (-g/2, g/2)]*((A.shape[1]-2)//2)+[(-F(1, 2), F(1, 2))]
    for j, (low, high) in enumerate(bounds):
        residual = -sum(x*F(A[i, j]) for i, x in prices.items())
        bound += min(low*residual, high*residual)
    support = []
    for i, price in prices.items():
        entry = dict(row=i, price=str(price))
        local = i-fixed
        if local >= 0:
            for run, (t, _, _) in enumerate(runs):
                if local < 2*len(t):
                    entry.update(run=run+1, time_s=float(t[local % len(t)]),
                                 sign=-1 if local < len(t) else 1)
                    break
                local -= 2*len(t)
        support.append(entry)
    bound = max(F(0), bound)
    return dict(lower_K=downward(bound), exact_K=str(bound), support=support)


def _check_cell(A, rhs, fixed, runs, dual, far_outliers):
    """Solve once, then seek disjoint subsets of the far observations."""
    size = A.shape[1]
    # Opposite inequalities at one time refer to the same observation.
    groups = np.concatenate([np.arange(fixed)-fixed]+[
        np.tile(np.arange(len(t))+sum(len(r[0]) for r in runs[:j]), 2)
        for j, (t, _, _) in enumerate(runs)])
    enabled = np.ones(len(A), dtype=bool)
    checks = []
    for attempt in range(far_outliers+1):
        active = np.zeros(len(A), dtype=bool)
        active[:fixed] = active[fixed::64] = True
        active &= enabled
        for _ in range(64):
            fit = linprog([0]*(size-1)+[1], A[active], rhs[active],
                          bounds=[(0, None), (None, None)]*((size-2)//2)+[(-.5, .5), (0, None)],
                          options=dict(primal_feasibility_tolerance=1e-9))
            if not fit.success:
                raise ArithmeticError(fit.message)
            violations = A@fit.x-rhs
            violations[~enabled] = -np.inf
            if np.max(violations) <= 2e-9:
                break
            active[np.argpartition(violations, -min(16, len(A)))[-16:]] = True
            active &= enabled
        else:
            raise ArithmeticError("row generation stalled")
        if attempt == 0:
            original = fit.fun
            violation = max(0., float(np.max(violations)))
        if dual or far_outliers:
            weights = np.zeros(len(A))
            weights[active] = fit.ineqlin.marginals
            checks.append(dual_floor(A, rhs, weights, fixed, runs))
            used = groups[(weights < 0) & (groups >= 0)]
            if not len(used) or checks[-1]["lower_K"] == 0:
                break
            enabled &= ~np.isin(groups, used)
    row = dict(floor_K=original, violation_K=violation)
    if dual or far_outliers:
        row["dual"] = checks[0]
    if far_outliers:
        row["additional_checks"] = checks[1:]
        row["robust_K"] = (min(check["lower_K"] for check in checks)
                           if len(checks) == far_outliers+1 else 0.)
    return row


def cover(runs, cells=32, k=15., initial_K=.5, near_K=0., far_K=0.,
          lag_s=0., mismatch_s=0., slew=1., skew_s=0., curvature=0., slew_only=False,
          loss=(1., 1.), k_range=None, dual=False, far_outliers=0, missing_near=False,
          continuous_near=False, kernel_skew=False, spatial_modes=None, averaged_slew=False,
          recent=False, spike_area=False, centred=False, ambient_K_s=0.,
          near_width_s=0., far_width_s=0., paired_widths=False, lag_area=False,
          reference_K_s=0., near_triangle=False, far_triangle=False, local_loss=False,
          tick_us=10000, layer_tents=False, spatial_mismatch=None):
    """Slew in K/s (TC3 only under continuous_near), curvature in K/s² for TC2."""
    if (len(runs) != 2 or type(cells) is not int or cells < 1 or not 0 < k < np.inf
            or not all(0 <= x < np.inf for x in
                       (initial_K, near_K, far_K, lag_s, mismatch_s, slew, skew_s, curvature, ambient_K_s,
                        reference_K_s))
            or mismatch_s > lag_s):
        raise ValueError("check runs, cells, conductivity and error allowances")
    if type(far_outliers) is not int or far_outliers < 0:
        raise ValueError("nonnegative integer far outlier count required")
    if continuous_near and (missing_near or curvature or slew_only):
        raise ValueError("continuous near band replaces knot, curvature and near slew assumptions")
    if lag_area and not (recent and centred and mismatch_s):
        raise ValueError("lag area needs recent centred tents and positive lag mismatch")
    if layer_tents and not centred:
        raise ValueError("layer tents require centred tents")
    if centred and not averaged_slew:
        raise ValueError("centred tents require averaged slew")
    if spike_area and not (recent and missing_near):
        raise ValueError("spike area requires recent history and a missing near sample")
    if recent and not (averaged_slew and kernel_skew and not slew_only):
        raise ValueError("recent history needs averaged slew, kernel skew and variation bounds")
    if averaged_slew and (continuous_near or curvature):
        raise ValueError("averaged slew replaces continuous band or curvature")
    if kernel_skew and not (continuous_near or averaged_slew):
        raise ValueError("kernel skew requires a continuous near band or averaged slew")
    low, high = loss
    kmin, kmax = k_range if k_range is not None else (k, k)
    shift = .001*float(F((spatial_mismatch or {}).get("shift_mm",0)))
    if not (0 < low <= high < np.inf and 0 < kmin <= kmax < np.inf and shift > -.005
            and (.009+shift)*np.sqrt(k*high/kmin) < L
            and (.009+shift)*np.sqrt(kmax/kmin) < L-.008):
        raise ValueError("check relative loss range and conductivity scaling")
    alpha = k/(RHO*C)
    interval = max(np.max(np.diff(t)) for t, a, b in runs)
    interpolation = min(curvature*interval**2/8, slew*interval/2)
    if averaged_slew:
        interpolation = slew*interval/2
    if (near_width_s or far_width_s) and not (averaged_slew and kernel_skew):
        raise ValueError("sample windows require averaged slew and kernel skew")
    if paired_widths and not (near_width_s or far_width_s):
        raise ValueError("provide at least one nonzero acquisition width")
    # A fixed far window can be applied to the whole linear system.
    # This assumes a history covering the window and averaged initial bounds.
    near_shift = (triangular_shift if near_triangle else mean_shift)(0., near_width_s)
    timing_shift = (triangular_shift if far_triangle else mean_shift)(skew_s, far_width_s)
    reach = skew_s+far_width_s/2
    if paired_widths:
        near_shift = paired_shift(near_width_s, far_width_s, near_triangle, far_triangle)
        timing_shift = reach = skew_s
    near_band = near_K+slew*near_shift
    boundary = near_band + interpolation
    readout = far_K if kernel_skew else far_K+skew_s*slew
    # Keep the entire near input but omit any TC3 row that could leave its time range.
    masks = [(t >= reach) & (t <= t[-1]-reach) if kernel_skew else np.ones(len(t), bool)
             for t, a, b in runs]
    observed = [(t[mask], a[mask], b[mask]) for (t, a, b), mask in zip(runs, masks)]
    if not any(np.any(mask) for mask in masks):
        raise ValueError("no complete far observation interval")

    spikes = [missing_knot(t, a, slew) if missing_near else (0., 0.) for t, a, b in runs]

    rows = []
    # Scale lengths by sqrt(reference k / actual conductivity), preserving d²/alpha.
    scale = np.sqrt(k/kmax)
    edges = np.linspace((.005+shift)*scale, (.009+shift)*np.sqrt(k/kmin), cells+1)
    losses = sorted({low, high})
    space = {}
    omitted = np.zeros(len(runs))
    if spatial_modes is not None:
        from .fin_spatial import spectral_grid
        for h in losses:
            for j, (t, a, b) in enumerate(runs):
                params = (L-.008)*scale, edges, alpha, alpha*M*M*h, spatial_modes
                y, dy = spectral_grid(t, a, *params)
                m, dm = spectral_grid(t, np.ones_like(a), *params)
                space[h, j] = y, m
                omitted[j] = max(omitted[j], dy+.5*dm)

    def endpoint(index):
        if space:
            return [[(space[h, j][0][index], space[h, j][1][index]) for j in range(len(runs))]
                    for h in losses]
        return [[transfer(t, a, edges[index]*np.sqrt(h), alpha*h, tick_us) for t, a, b in runs]
                for h in losses]

    if layer_tents:
        from .fin_layers import layers, bound
        profiles = [layers(np.diff(t)) for t, _, _ in runs]
    suffixes = []
    if recent:
        for t, a, b in runs:
            cuts = sorted({int(t.searchsorted(x)) for x in (0., 20., 40., 60., 100., 200., 400.)})
            suffixes.append([(t[i], [(s, envelope(t[i:], a[i:], s))
                                    for s in (0., .01, .025, .05, .1, .2, .4)])
                             for i in cuts if i < len(t)])

    first = endpoint(0)
    for index, (lo, hi) in enumerate(zip(edges, edges[1:]), 1):
        second = endpoint(index)
        corners = first+second
        tail = image_tail(hi*np.sqrt(low), (L-.008)*scale*np.sqrt(low))
        remainder = .75*((hi-lo)/lo)**2 + loss_remainder(low, high, (lo, hi) if local_loss else None)
        gain = np.exp(-M*lo*np.sqrt(low))+tail
        ambient = ambient_K_s*ambient_time(hi, alpha, alpha*M*M*low, lag_s, mismatch_s,
                                            alpha*M*M*high)
        # One (g, gu) pair per corner, followed by v and e.
        size = 2*len(corners)+2
        total = np.zeros(size)
        total[:-2:2] = 1.
        A = [total, -total]
        rhs = [1.05, -.95]
        for i in range(0, size-2, 2):
            for sign in (-1, 1):
                row = np.zeros(size)
                row[i:i+2] = [-.5, sign]
                A.append(row)
                rhs.append(0.)
        fixed = len(A)
        blocks, limits = [np.array(A)], [np.array(rhs)]
        for j, (t, a, b) in enumerate(runs):
            model = np.column_stack([*[np.c_[c[j][0], -c[j][1]] for c in corners], np.ones_like(t)])
            earliest = np.maximum(0., t-reach) if kernel_skew else t
            initial = initial_K*startup(earliest, hi*np.sqrt(low), alpha*low, lag_s, gain)
            reference = 0.
            if reference_K_s:
                reference = reference_K_s*reference_time(
                    t+reach if kernel_skew else t, hi, alpha, alpha*M*M*low,
                    alpha*M*M*high, mismatch_s)
            timing = 0.
            if kernel_skew:
                # Nominal boundary ramp plus its step from zero at startup.
                peaks = peak_sum(alpha, lo, hi, (L-.008)*scale)
                timing = timing_shift*(gain*max(abs(np.diff(a)/np.diff(t)))+peaks*(abs(a[0])+.5))
            height, area = spikes[j]
            peak = 6**1.5*np.exp(-1.5)/np.sqrt(4*np.pi)*alpha/lo**2
            spike = peak*area+tail*height
            lag_band = boundary
            if lag_area:
                # Positive and negative parts of the direct derivative together
                # have mass <= 2P, sum of maxima <= 2D and variation <= 4D.
                slope = kernel_slope(alpha, lo, alpha*M*M*high)
                lag_chord = centred_slew(np.diff(t), slew, 2*peak, 2*slope)
                if layer_tents:
                    lag_chord = min(lag_chord, bound(profiles[j], slew, 2*peak, 2*slope))
                lag_band = near_band+lag_chord/(2*peak)
            lines = [(gain*slew, 0.)]
            if mismatch_s and continuous_near:
                peaks = peak_sum(alpha, lo, hi, (L-.008)*scale)
                lines = rough_variation(t, a, peaks, gain)
            elif mismatch_s and not slew_only:
                lines = variation(t, a, alpha, lo, gain, tail, slew)
            # Any line is valid at every error level. Select for the 0.1 K question.
            intercept, coeff = min(lines, key=lambda line: line[0]+line[1]*(lag_band+height+.1))
            intercept += coeff*height
            if recent:
                # A smooth approximation of the nominal polygon tightens timing.
                speed = min(v for v, c in rough_variation(t, a, peaks, gain))
                timing = timing_shift*(speed+peaks*(abs(a[0])+.5))
                if mismatch_s:
                    # Candidate lines all have the same slope 2*peak. Use the
                    # actual slew for the old part and for all reflected images.
                    cost = np.full_like(t, np.inf, dtype=float)
                    for cut, errors in suffixes[j]:
                        past = old_mass(earliest-cut, hi, alpha, alpha*M*M*low, lag_s, gain)
                        value = min(gain*s+2*peak*err for s, err in errors)
                        excess = 2*peak*height
                        if spike_area:
                            # Integrate the isolated excess against the delayed kernel
                            # derivative. At the cut a one-sided triangle fits under
                            # the older tail of that same nonnegative kernel.
                            slope = kernel_slope(alpha, lo, alpha*M*M*high)
                            edge = np.minimum(peak, np.sqrt(2*slope*past))
                            excess = np.minimum(excess, area*slope+height*edge)
                        cost = np.minimum(cost, value+slew*(tail+past)+excess)
                    use = cost+2*peak*(lag_band+.1) < intercept+coeff*(lag_band+.1)
                    intercept = np.where(use, cost, intercept)
                    coeff = np.where(use, 2*peak, coeff)
            propagated = gain + mismatch_s*coeff
            transmitted = propagated*boundary
            if averaged_slew:
                peaks = peak_sum(alpha, lo, hi, (L-.008)*scale)
                chord = (centred_slew(np.diff(t), slew, gain, peaks) if centred else
                         integrated_slew(interval, slew, gain, peaks))
                if layer_tents:
                    chord = min(chord, bound(profiles[j], slew, gain, peaks))
                transmitted = (gain*near_band + chord
                               + mismatch_s*coeff*lag_band)
            # A finite spectral corner also differs from its half-line counterpart.
            geometry = (2*tail if space else tail)+remainder
            extra = readout + 1.05*(timing + ambient + reference + spike + transmitted + mismatch_s*intercept
                                     + initial + omitted[j] + geometry*(max(abs(a))+.5))
            if spatial_mismatch is not None:
                from .fin_apertures import spatial_price
                price = spatial_price(spatial_mismatch,lo*np.sqrt(kmin/k))
                if price:
                    # For the unforced initial component split the far
                    # filter integral at half time. Both averages of the
                    # initial component are bounded by comparison.
                    old = np.exp(-alpha*M*M*low*earliest/2)
                    if lag_s:
                        old = np.minimum(1., old+np.exp(-earliest/(2*lag_s)))
                    extra += 1.05*(2*initial_K*old+price*spatial_mismatch["amplitude_K"][j])
                    propagated += price
            for sign in (-1, 1):
                mask = masks[j]
                blocks.append(np.c_[sign*model[mask], np.broadcast_to(-1.-1.05*propagated, t.shape)[mask]])
                limits.append((sign*b+extra)[mask])
        A, rhs = np.vstack(blocks), np.concatenate(limits)
        row = _check_cell(A, rhs, fixed, observed, dual, far_outliers)
        row["effective_mm"] = [lo*1000, hi*1000]
        if kmin == k == kmax:
            row["spacing_mm"] = row["effective_mm"]
        rows.append(row)
        first = second
    result = dict(k_W_mK=k, k_range=[kmin, kmax], loss=loss, initial_K=initial_K, near_K=near_K, far_K=far_K,
                lag_s=lag_s, mismatch_s=mismatch_s, slew_only=slew_only, slew_K_s=slew, skew_s=skew_s,
                curvature_K_s2=curvature, interpolation_K=interpolation,
                min_floor_K=min(r["floor_K"] for r in rows), rows=rows)
    if local_loss:
        result["local_loss"] = True
    if space:
        result.update(spatial_modes=spatial_modes, series_tail_K=omitted.tolist())
    if near_width_s or far_width_s:
        result.update(near_width_s=near_width_s, far_width_s=far_width_s,
                      near_band_K=near_band, mean_shift_s=timing_shift, reach_s=reach)
    if paired_widths:
        result.update(paired_widths=True, initial_bounds_on_window_means=True)
    if near_triangle or far_triangle:
        result.update(near_triangle=near_triangle, far_triangle=far_triangle)
    if reference_K_s:
        result["reference_K_s"] = reference_K_s
    if ambient_K_s:
        result["ambient_K_s"] = ambient_K_s
    if layer_tents:
        result["layer_tents"] = True
    if lag_area:
        result["lag_area"] = True
    if centred:
        result["centred"] = True
    if spike_area:
        result["spike_area"] = True
    if recent:
        result["recent"] = True
    if averaged_slew:
        result["averaged_slew"] = True
    if continuous_near:
        result["continuous_near"] = True
        result["far_slew_K_s"] = result.pop("slew_K_s")
    if kernel_skew:
        if averaged_slew:
            result["near_slew_K_s"] = result.pop("slew_K_s")
        else:
            result.pop("far_slew_K_s")
        result["kernel_skew"] = True
        result["omitted_far_times_s"] = [t[~m].tolist() for (t, a, b), m in zip(runs, masks)]
    if missing_near:
        result["near_excess"] = [dict(height_K=h, area_K_s=w) for h, w in spikes]
    if far_outliers:
        result["far_outliers"] = far_outliers
        result["min_robust_K"] = min(row["robust_K"] for row in rows)
    if dual or far_outliers:
        result["min_dual_K"] = min(row["dual"]["lower_K"] for row in rows)
    return result


def clock_box(options, seconds_per_nominal_second, far_rate):
    """Enclose one common physical time scale in nominal seconds for point data."""
    lo, hi = seconds_per_nominal_second
    if not 0 < lo <= hi < np.inf:
        raise ValueError("need ordered positive seconds per nominal second")
    if options.get("near_width_s") or options.get("far_width_s"):
        raise ValueError("clock scaling currently requires point measurements")
    result = dict(options)
    k = options.get("k", 15.)
    kmin, kmax = options.get("k_range") or (k, k)
    a, b = options.get("loss", (1., 1.))
    result.update(k_range=[lo*kmin, hi*kmax], loss=[lo*a, hi*b])
    for key in ("lag_s", "mismatch_s", "skew_s"):
        result[key] = options.get(key, 0.)/lo
    for key in ("ambient_K_s", "reference_K_s"):
        result[key] = options.get(key, 0.)*hi
    result["slew"] = options.get("slew", 1.)*hi
    result["curvature"] = options.get("curvature", 0.)*hi**2
    if far_rate is not None:
        # Independent far zero now drifts in physical time. Moving it
        # to the labelled instant costs rate times physical skew.
        result["far_K"] = options.get("far_K", 0.)+far_rate*options.get("skew_s", 0.)
        far_rate *= hi
    return result, far_rate


def checked_clock(case, runs, options):
    """Project physical point samples to an affine clock before clock_box."""
    from os_physics import solve
    if case.get("kind") != "clock_checks":
        raise ValueError("expected independent clock checks")
    audit = solve(case)
    if not audit["feasible"]:
        raise ValueError("inconsistent independent clock checks")
    if (len(runs) != 2 or set(case["runs"]) != {"first", "second"} or
            any(case["runs"][name]["end_s"] != times[-1]
                for name, (times, _, _) in zip(("first", "second"), runs))):
        raise ValueError("clock checks must match both run durations")
    if not (options.get("averaged_slew") and options.get("kernel_skew")):
        raise ValueError("need averaged slew and kernel skew")
    if min(options["near_K"], options["skew_s"]) < 0:
        raise ValueError("negative sample allowances")
    radius = float(F(audit["radius_s"]))
    moved = dict(options)
    moved["near_K"] += options["slew"]*radius
    moved["skew_s"] += radius
    return moved, [float(F(x)) for x in audit["scale"]], audit


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--cells", type=int, default=32)
    p.add_argument("--k", type=float, default=15.)
    p.add_argument("--initial-K", type=float, default=.5)
    p.add_argument("--near-K", type=float, default=0.)
    p.add_argument("--far-K", type=float, default=0.)
    p.add_argument("--lag-s", type=float, default=0.)
    p.add_argument("--mismatch-s", type=float, default=0.)
    p.add_argument("--skew-s", type=float, default=0.)
    p.add_argument("--slew", type=float, default=1.)
    p.add_argument("--slew-only", action="store_true")
    p.add_argument("--curvature", type=float, default=0.)
    p.add_argument("--local-loss", action="store_true")
    p.add_argument("--loss", type=float, nargs=2, default=[1., 1.])
    p.add_argument("--k-range", type=float, nargs=2)
    p.add_argument("--dual", action="store_true")
    p.add_argument("--far-outliers", type=int, default=0)
    p.add_argument("--missing-near", action="store_true")
    p.add_argument("--far-drift-K-s", type=float)
    p.add_argument("--terminal-C", type=float)
    clocks = p.add_mutually_exclusive_group()
    clocks.add_argument("--clock-checks", type=Path)
    clocks.add_argument("--seconds-per-nominal-second", type=float, nargs=2)
    p.add_argument("--ideal-timer", action="store_true")
    p.add_argument("--continuous-near", action="store_true")
    p.add_argument("--near-triangle", action="store_true")
    p.add_argument("--far-triangle", action="store_true")
    p.add_argument("--paired-widths", action="store_true")
    p.add_argument("--near-width-s", type=float, default=0.)
    p.add_argument("--far-width-s", type=float, default=0.)
    p.add_argument("--reference-K-s", type=float, default=0.)
    p.add_argument("--ambient-K-s", type=float, default=0.)
    p.add_argument("--lag-area", action="store_true")
    p.add_argument("--layer-tents", action="store_true")
    p.add_argument("--centred", action="store_true")
    p.add_argument("--spike-area", action="store_true")
    p.add_argument("--recent", action="store_true")
    p.add_argument("--averaged-slew", action="store_true")
    p.add_argument("--kernel-skew", action="store_true")
    p.add_argument("--spatial-modes", type=int)
    args = vars(p.parse_args())
    runs = records(args.pop("first"), args.pop("second"))
    terminal = args.pop("terminal_C")
    if terminal is not None:
        from .fin_junction import remap
        if args["near_width_s"] or args["far_width_s"]:
            p.error("nonlinear junction interpretation needs point indications")
        runs = remap(runs, terminal)
    ideal = args.pop("ideal_timer")
    if ideal:
        from .fin_logger import ideal_timer
        runs = ideal_timer(runs)
    rate = args.pop("far_drift_K_s")
    clock = args.pop("seconds_per_nominal_second")
    checks = args.pop("clock_checks")
    if checks is not None:
        args, clock, audit = checked_clock(json.loads(checks.read_text()), runs, args)
    if clock is not None:
        args, rate = clock_box(args, clock, rate)
    if rate is not None:
        args["dual"] = True
    result = cover(runs, **args)
    if checks is not None:
        result["clock_checks"] = audit
    if clock is not None:
        result.update(seconds_per_nominal_second=clock, far_drift_at_physical_sample=True)
    if terminal is not None:
        result.update(terminal_C=terminal, compensation_C=0., budget_on_remapped_rise=True)
    if ideal:
        result["ideal_period_s"] = .2
    if rate is not None:
        result.update(far_drift_K_s=rate, drift_floors_K=drift_floors(result["rows"], rate))
    print(json.dumps(result, allow_nan=False))
