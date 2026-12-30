"""Energy bounds when some direct bead heating is relocated onto the contact patch."""
from fractions import Fraction as F
from math import isqrt


def bead_compliance(contrast):
    """Upper static K/W at the bead by relaxing lateral conduction."""
    c = F(contrast)
    if abs(c) > 1:
        raise ValueError("depth contrast must lie in [-1, 1]")
    axial = F(1, 20)
    return 1/(F(1, 100)+sum(h*axial/(h+axial)/10 for h in (1-c, 1+c)))


def _root_upper(square):
    scale = 10**18
    floor = isqrt(square*scale**2//1)
    return F(floor+int(floor**2 < square*scale**2), scale)


def patch_limits(contrast, peak_W_m2, rms_W_m2=None, imbalance_W=None):
    """Endpoint bounds (lower-quarter W, upper-quarter W, W K) at full relocation."""
    compliance = bead_compliance(contrast)
    # 10 mm square in unit coordinates, each contact half has area 0.1.
    if not 5000 <= peak_W_m2 < float("inf"):
        raise ValueError("full relocation requires at least 5000 W/m² over the patch")
    peak = F(peak_W_m2)/10000
    total, axial = F(1, 10), F(1, 20)
    largest = min(peak/10, total)
    if imbalance_W is not None:
        if not 0 <= imbalance_W < float("inf"):
            raise ValueError("nonnegative finite power imbalance required")
        largest = min(largest, (total+F(imbalance_W))/2)
    moment = peak*total
    if rms_W_m2 is not None:
        if not 5000 <= rms_W_m2 < float("inf"):
            raise ValueError("full relocation requires RMS of at least 5000 W/m²")
        moment = min(moment, F(1, 5)*(F(rms_W_m2)/10000)**2)
        # 10*(p² + (0.1-p)²) <= moment by Cauchy on both half patches.
        largest = min(largest, total/2+_root_upper((moment-F(1, 20))/20))
    g = (1+F(contrast), 1-F(contrast))
    weak = int(g[1] < g[0])
    high, low_weight = 1/(g[weak]+axial), 1/(g[1-weak]+axial)
    endpoints = []
    for low in sorted({total-largest, largest}):
        # The weak half has the larger weight. Its squared flux cannot
        # consume the other half's minimum moment. This upper bound and
        # the magnitude of the residual both increase with weak power.
        loads = (low, total-low)
        weak_square = min(peak*loads[weak], moment-10*loads[1-weak]**2)
        face = low_weight*moment+(high-low_weight)*weak_square
        residual = sum(h*p/(h+axial) for p, h in zip(loads, g))-total
        endpoints.append((*loads, face+compliance*residual**2))
    return endpoints


def spill_energy(contrast, peak_W_m2=None, rms_W_m2=None, imbalance_W=None):
    """Upper squared static dual norm in W K of a 0.1 W load relocation."""
    if peak_W_m2 is not None:
        return max(d for _, _, d in patch_limits(contrast, peak_W_m2, rms_W_m2, imbalance_W))
    if rms_W_m2 is not None or imbalance_W is not None:
        raise ValueError("shape constraints require a peak flux")
    compliance = bead_compliance(contrast)
    g = (1-F(contrast), 1+F(contrast))
    axial = F(1, 20)
    # Each half of the shielded patch receives 50 mW, and the bead
    # loses 100 mW. Eliminate the face in the relaxed energy form.
    face = sum(F(91, 3000)/(h+axial) for h in g)
    residual = sum(h/(h+axial)/20 for h in g)-F(1, 10)
    return face+compliance*residual**2


def spill_levels(seconds, peak, windows):
    """Causal (normalized peak, duration) pairs in decreasing peak order."""
    if windows is None:
        return [(F(peak), F(seconds))]
    windows = tuple(windows)
    if not windows:
        raise ValueError("expected nonempty relocation windows")
    previous, levels = 0, []
    for start, end, scale in windows:
        if not previous <= start < end < float("inf") or not 0 <= scale <= 1:
            raise ValueError("ordered disjoint windows with peak scales in [0,1] required")
        previous = end
        duration = min(F(seconds), F(end))-F(start)
        if duration > 0 and scale:
            levels.append((F(peak)*F(scale), duration))
    return sorted(levels, reverse=True)


def spill_integral(levels, energy_J):
    """Maximum integral of squared normalized power with a total energy budget."""
    if energy_J is None:
        return sum(peak**2*duration for peak, duration in levels)
    if not 0 <= energy_J < float("inf"):
        raise ValueError("nonnegative finite relocated energy required")
    # u = actual relocated power / 0.1 W. Since u² <= peak*u,
    # filling the largest caps first gives an attainable upper bound.
    remaining, total = 10*F(energy_J), F(0)
    for peak, duration in sorted(levels, reverse=True):
        spent = min(remaining, peak*duration)
        total += peak*spent
        remaining -= spent
    return total


def spill_cost(contrast, seconds, gain, fraction, peak_W_m2=None, rms_W_m2=None, imbalance_W=None,
               *, energy_J=None, windows=None):
    """Peak bead error in K, including a passive unit-gain readout filter."""
    if not (0 <= fraction <= 1 and 0 <= seconds < float("inf") and 0 <= gain < float("inf")):
        raise ValueError("check spill fraction, heater duration and gain")
    # d(T' C T)/dt <= load' inv(K) load / 2 by completing the square.
    # C >= 0.00205 e_bead e_bead'. Round the root upward in K.
    energy = spill_energy(contrast, peak_W_m2, rms_W_m2, imbalance_W)
    peak = F(gain)*F(fraction)
    integral = spill_integral(spill_levels(seconds, peak, windows), energy_J)
    return _root_upper(energy*integral/F(41, 10000))


def energy_lines(contrast, seconds, gain, fraction, *shape, windows=None):
    """Affine upper bounds (K, K/sqrt(J)) for the rounded relocation cost."""
    if windows is not None:
        windows = tuple(map(tuple, windows))
    plateau = spill_cost(contrast, seconds, gain, fraction, *shape, windows=windows)
    levels = spill_levels(seconds, F(gain)*F(fraction), windows)
    peak = levels[0][0] if levels else F(0)
    square = spill_energy(contrast, *shape)*10*peak/F(41, 10000)
    # Cover spill_cost's final ceiling even between exact root multiples.
    return ((plateau, F(0)), (F(1, 10**18), _root_upper(square)))
